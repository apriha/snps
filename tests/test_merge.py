from __future__ import annotations

from collections import deque

import numpy as np
import pandas as pd
import pytest

from snps.data import SNPData
from snps.exceptions import ResourceError, SNPsError
from snps.ops.merge import MergeError, merge
from snps.results import MergeReport
from snps.testing import create_snp_df
from tests.support import FakeResources
from tests.support.cases import generic_snps


def _observations() -> pd.DataFrame:
    return pd.DataFrame(
        [["1", 101, "AA", "1", 101, "GG", 1], ["1", 104, "TT", "1", 144, "TT", 1]],
        columns=[
            "chrom",
            "pos",
            "genotype",
            "chrom_added",
            "pos_added",
            "genotype_added",
            "input_index",
        ],
        index=pd.Index(["rs1", "rs4"], name="rsid", dtype="str"),
        dtype=object,
    ).astype({"pos": np.uint32, "pos_added": np.uint32, "input_index": np.int64})


def _summary(*rows: tuple[tuple[str, ...], int, int, int]) -> pd.DataFrame:
    return pd.DataFrame(
        rows,
        columns=[
            "source",
            "common_count",
            "position_discrepancies",
            "genotype_conflicts",
        ],
        index=pd.RangeIndex(len(rows), name="input_index"),
    )


def _rsids(*labels: str) -> pd.Index:
    return pd.Index(labels, dtype="str", name="rsid")


@pytest.mark.parametrize("build", [37, 38])
def test_merge_calls_and_positions(build: int) -> None:
    first = create_snp_df(
        ["rs2", "rs1", "rs3", "rs4"],
        ["1"] * 4,
        [102, 101, 103, 104],
        ["AG", "AA", np.nan, "TT"],
    ).assign(phased=[True, True, False, True])
    added = create_snp_df(
        ["rs1", "rs2", "rs3", "rs4", "rs5"],
        ["1"] * 5,
        [101, 102, 103, 144, 105],
        ["GG", "GA", "CT", "TT", "CC"],
    ).assign(phased=[True, True, True, False, True])
    if build == 38:
        added["pos"] += 100
        unplaced = create_snp_df(["rs6"], ["1"], [245], ["CC"]).assign(phased=False)
        added = pd.concat([added, unplaced])
    block = {
        "original": {"seq_region_name": "1", "start": 201, "end": 244, "strand": 1},
        "mapped": {"seq_region_name": "1", "start": 101, "end": 144, "strand": 1},
    }
    resources = FakeResources(assembly_mapping_data={"1": {"mappings": [block]}})
    datasets = deque(
        [
            SNPData(
                first,
                build=37,
                build_original=36,
                build_detected=True,
                source=("unknown",),
            ),
            SNPData(added, build=build, source=("VCF", "unknown")),
        ]
    )
    before = added.copy()
    plain = merge(datasets, resources=resources)
    merged, report = merge(datasets, resources=resources, return_report=True)

    expected = create_snp_df(
        ["rs1", "rs2", "rs3", "rs4", "rs5"],
        ["1"] * 5,
        [101, 102, 103, 104, 105],
        [np.nan, "AG", "CT", "TT", "CC"],
    )
    for data in plain, merged:
        assert (data.build, data.build_original) == (37, 36)
        assert not data.build_detected
        assert data.source == ("unknown", "VCF")
        pd.testing.assert_frame_equal(data.frame, expected)
        assert data.phased.tolist() == [False, True, True, False, True]

    merged.frame.pos.array[0] = 1
    _overwrite(merged.frame.index)
    pd.testing.assert_frame_equal(added, before)
    assert first.loc["rs1", "pos"] == 101
    assert isinstance(report, MergeReport)
    for select, rows in (
        (report.discrepant_positions, _observations().iloc[[1]]),
        (report.discrepant_genotypes, _observations().iloc[[0]]),
    ):
        for table in (
            select(),
            select(input_index=None),
            select(input_index=np.int64(1)),
        ):
            pd.testing.assert_frame_equal(table, rows, check_index_type=True)
        pd.testing.assert_frame_equal(
            select(input_index=0), rows.iloc[:0], check_index_type=True
        )
    pd.testing.assert_frame_equal(
        report.summary,
        _summary((("unknown",), 0, 0, 0), (("VCF", "unknown"), 4, 1, 1)),
    )
    pd.testing.assert_index_equal(report.common_rsids(0), _rsids(), exact=True)
    pd.testing.assert_index_equal(
        report.common_rsids(1), _rsids("rs2", "rs1", "rs3", "rs4"), exact=True
    )


def test_chromosome_selection() -> None:
    first = create_snp_df(["rs1", "rs2"], ["1", "X"], [101, 102], ["AA", "A"])
    added = create_snp_df(
        ["rs1", "rs3", "rs4"], ["1", "X", "1"], [101, 103, 104], ["GG", "T", "GG"]
    )
    last = create_snp_df(["rs3"], ["X"], [103], ["G"])
    datasets = [
        SNPData(
            frame.astype({"chrom": "category", "genotype": "category"}),
            build=37,
            source=(source,),
            build_detected=True,
        )
        for frame, source in [(first, "unknown"), (added, "VCF"), (last, "unknown")]
    ]
    merged, report = merge(datasets, chrom="X", return_report=True)
    assert merged.build_detected
    assert merged.source == ("unknown", "VCF")
    assert merged.frame.index.tolist() == ["rs1", "rs2", "rs3"]
    assert merged.frame.genotype.iloc[:2].tolist() == ["AA", "A"]
    assert pd.isna(merged.frame.genotype.iloc[2])
    pd.testing.assert_frame_equal(
        report.summary,
        _summary((("unknown",), 0, 0, 0), (("VCF",), 0, 0, 0), (("unknown",), 1, 0, 1)),
    )
    pd.testing.assert_index_equal(report.common_rsids(1), _rsids(), exact=True)
    pd.testing.assert_index_equal(report.common_rsids(2), _rsids("rs3"), exact=True)
    conflicts = report.discrepant_genotypes()
    assert conflicts.index.tolist() == ["rs3"]
    assert conflicts.input_index.tolist() == [2]
    pd.testing.assert_frame_equal(report.discrepant_genotypes(input_index=2), conflicts)
    pd.testing.assert_frame_equal(
        report.discrepant_genotypes(input_index=1), conflicts.iloc[:0]
    )
    pd.testing.assert_frame_equal(
        report.discrepant_positions(), _observations().iloc[:0], check_index_type=True
    )


def test_repeated_sources_and_position_discrepancies() -> None:
    datasets = [
        SNPData(
            create_snp_df(["rs4"], ["1"], [pos], ["TT"]),
            build=37,
            source=("unknown", "unknown"),
        )
        for pos in (104, 144, 104, 145)
    ]
    merged, report = merge(datasets, return_report=True)
    assert merged.source == ("unknown",)
    assert report.summary.source.tolist() == [("unknown", "unknown")] * 4
    assert report.summary.position_discrepancies.tolist() == [0, 1, 0, 1]
    positions = report.discrepant_positions()
    assert positions.index.tolist() == ["rs4", "rs4"]
    assert positions.pos_added.tolist() == [144, 145]
    assert positions.input_index.tolist() == [1, 3]
    pd.testing.assert_frame_equal(
        report.discrepant_positions(input_index=1), positions.iloc[:1]
    )
    pd.testing.assert_frame_equal(
        report.discrepant_positions(input_index=2), positions.iloc[:0]
    )
    pd.testing.assert_frame_equal(
        report.discrepant_positions(input_index=3), positions.iloc[1:]
    )


@pytest.mark.parametrize("case", ["chromosome", "empty", "unmapped"])
@pytest.mark.parametrize("return_report", [False, True])
def test_no_incoming_rows_with_categories(case: str, return_report: bool) -> None:
    first = create_snp_df(["rs1"], ["1"], [10], ["AG"]).assign(phased=True)
    added = create_snp_df(["rs2"], ["MT"], [20], ["D"]).astype(
        {"chrom": "category", "genotype": "category"}
    )
    if case == "empty":
        added = added.iloc[:0]
    result = merge(
        [
            SNPData(first, build=37, source=("VCF",), build_detected=True),
            SNPData(added, build=38 if case == "unmapped" else 37, source=("unknown",)),
        ],
        chrom="1" if case == "chromosome" else None,
        resources=FakeResources(assembly_mapping_data={}),
        return_report=return_report,
    )
    if return_report:
        result, report = result
        pd.testing.assert_frame_equal(
            report.summary,
            _summary((("VCF",), 0, 0, 0), (("unknown",), 0, 0, 0)),
        )
        pd.testing.assert_index_equal(report.common_rsids(1), _rsids(), exact=True)
        assert (
            report.discrepant_positions().empty and report.discrepant_genotypes().empty
        )
    assert result.source == ("VCF", "unknown")
    assert result.build == 37 and not result.build_detected
    pd.testing.assert_frame_equal(result._frame, first)
    result.frame.pos.array[0] = 1
    assert first.at["rs1", "pos"] == 10


@pytest.mark.parametrize("return_report", [False, True])
def test_discrepancy_thresholds(return_report: bool) -> None:
    first = generic_snps()
    added = first.copy()
    added.loc["rs1", "genotype"] = "GG"
    added.loc["rs4", "pos"] = 144
    datasets = [SNPData(frame, build=37) for frame in (first, added)]
    with pytest.raises(MergeError, match="position") as error:
        merge(datasets, discrepant_positions_threshold=1, return_report=return_report)
    assert isinstance(error.value, SNPsError)
    with pytest.raises(MergeError, match="genotype"):
        merge(datasets, discrepant_genotypes_threshold=1, return_report=return_report)
    pd.testing.assert_frame_equal(first, generic_snps())


@pytest.mark.parametrize("return_report", [False, True])
def test_invalid_inputs(return_report: bool) -> None:
    data = SNPData(build=37)
    with pytest.raises(ValueError, match="dataset"):
        merge([], return_report=return_report)
    for build in (0, 39, 37.0):
        with pytest.raises(ValueError, match="build"):
            merge([data, SNPData(build=build)], return_report=return_report)
    with pytest.raises(ValueError, match="build"):
        merge([data, SNPData(build=38)], remap=False, return_report=return_report)
    repeated = generic_snps().iloc[[0, 0]]
    flagged = generic_snps().iloc[[4]].assign(genotype_conflicted=True)
    for frame in repeated, flagged:
        with pytest.raises(ValueError, match="rsID"):
            merge([data, SNPData(frame, build=37)], return_report=return_report)
    for option in ("discrepant_positions_threshold", "discrepant_genotypes_threshold"):
        for value in (0, -1, True, 1.5):
            with pytest.raises(ValueError, match="threshold"):
                merge([data], return_report=return_report, **{option: value})


@pytest.mark.parametrize("return_report", [False, True])
def test_provider_failure(return_report: bool) -> None:
    def unavailable(source: str, target: str) -> None:
        raise ResourceError(f"Cannot map {source} to {target}")

    with pytest.raises(ResourceError, match="GRCh38 to GRCh37"):
        merge(
            [SNPData(build=37), SNPData(generic_snps(), build=38)],
            resources=FakeResources(assembly_mapping_data=unavailable),
            return_report=return_report,
        )


def _overwrite(index: pd.Index, value: str | int = "other") -> None:
    labels = index.to_numpy(copy=False)
    labels.setflags(write=True)
    labels[0] = value


@pytest.mark.parametrize("return_report", [False, True])
def test_single_input_is_independent(return_report: bool) -> None:
    frame = generic_snps().astype({"genotype": "category"})
    data = SNPData(frame, build=37)
    result = merge([data], return_report=return_report)
    if return_report:
        result, report = result
        pd.testing.assert_frame_equal(report.summary, _summary(((), 0, 0, 0)))
        pd.testing.assert_index_equal(report.common_rsids(0), _rsids(), exact=True)
        for table in report.discrepant_positions(), report.discrepant_genotypes():
            pd.testing.assert_frame_equal(
                table, _observations().iloc[:0], check_index_type=True
            )
    result.frame.pos.array[0] = 1
    result.phased.array[0] = True
    _overwrite(result.frame.index)
    _overwrite(result.frame.genotype.cat.categories)
    pd.testing.assert_frame_equal(
        data.frame, generic_snps().astype({"genotype": "category"})
    )
    assert not data.phased.any()


def test_report_input_index() -> None:
    _, report = merge([SNPData(build=37)], return_report=True)
    for select in (
        report.common_rsids,
        report.discrepant_positions,
        report.discrepant_genotypes,
    ):
        for index in (-1, 1, 2**100):
            with pytest.raises(IndexError):
                select(input_index=index)
        for index in (False, np.bool_(True), 0.0, "0"):
            with pytest.raises(TypeError):
                select(input_index=index)
    with pytest.raises(TypeError):
        report.common_rsids(None)


def test_report_owns_observations_and_rsids() -> None:
    rows = _observations().astype({"genotype": "category"})
    inputs = [((), _rsids(), 0, 0), (("VCF",), rows.index, 1, 1)]
    report = MergeReport(inputs, rows.iloc[1:], rows.iloc[:1])
    inputs.clear()
    for table in (
        rows,
        report.discrepant_positions(),
        report.discrepant_genotypes(),
        report.discrepant_positions(input_index=1),
        report.discrepant_genotypes(input_index=1),
    ):
        table.pos.array[0] = 1
        table.input_index.array[0] = 9
        _overwrite(table.genotype.cat.categories)
        _overwrite(table.index)
        _overwrite(table.columns)
    summary = report.summary
    summary.at[1, "source"] = ()
    summary.common_count.array[1] = 0
    _overwrite(summary.index, 9)
    _overwrite(summary.columns)
    _overwrite(report.common_rsids(1))

    expected = _observations().astype({"genotype": "category"})
    pd.testing.assert_frame_equal(report.discrepant_positions(), expected.iloc[1:])
    pd.testing.assert_frame_equal(report.discrepant_genotypes(), expected.iloc[:1])
    pd.testing.assert_frame_equal(
        report.summary, _summary(((), 0, 0, 0), (("VCF",), 2, 1, 1))
    )
    pd.testing.assert_index_equal(
        report.common_rsids(np.int64(1)), expected.index, exact=True
    )
