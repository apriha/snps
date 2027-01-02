from __future__ import annotations

from collections import deque

import numpy as np
import pandas as pd
import pytest

from snps.data import SNPData
from snps.exceptions import ResourceError, SNPsError
from snps.ops.clean import clean, deduplicate_rsids
from snps.ops.merge import MergeError, merge
from snps.ops.remap import remap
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


def _summary(
    *rows: tuple[tuple[str, ...], int, int, float | None, int, int],
) -> pd.DataFrame:
    return pd.DataFrame(
        rows,
        columns=[
            "source",
            "common_count",
            "compared_count",
            "concordance",
            "position_discrepancy_count",
            "genotype_discrepancy_count",
        ],
        index=pd.RangeIndex(len(rows), name="input_index"),
    ).astype({"concordance": "Float64"})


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
        ["rs1", "rs2", "rs3", "rs5"],
        ["1"] * 4,
        [101, 102, 103, 105],
        [np.nan, "AG", "CT", "CC"],
    )
    for data in plain, merged:
        assert (data.build, data.build_original) == (37, 36)
        assert not data.build_detected
        assert data.source == ("unknown", "VCF")
        pd.testing.assert_frame_equal(data.frame, expected)
        assert data.phased.tolist() == [False, True, True, True]
        assert data._genotype_conflicted.tolist() == [True, False, False, False]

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
        _summary(
            (("unknown",), 0, 0, None, 0, 0), (("VCF", "unknown"), 4, 2, 0.5, 1, 1)
        ),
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
        _summary(
            (("unknown",), 0, 0, None, 0, 0),
            (("VCF",), 0, 0, None, 0, 0),
            (("unknown",), 1, 1, 0.0, 0, 1),
        ),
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
            create_snp_df(["rs4", "rs5"], ["1", "1"], [pos, other], ["TT", "AA"]),
            build=37,
            source=("unknown", "unknown"),
        )
        for pos, other in [(104, 105), (144, 105), (104, 105), (145, 146)]
    ]
    merged, report = merge(datasets, return_report=True)
    assert merged.source == ("unknown",)
    assert merged.frame.empty
    assert report.summary.common_count.tolist() == [0, 2, 2, 2]
    assert report.summary.compared_count.tolist() == [0, 0, 0, 0]
    assert report.summary.source.tolist() == [("unknown", "unknown")] * 4
    assert report.summary.position_discrepancy_count.tolist() == [0, 1, 0, 1]
    positions = report.discrepant_positions()
    assert positions.index.tolist() == ["rs4", "rs5"]
    assert positions.pos.tolist() == [104, 105]
    assert positions.pos_added.tolist() == [144, 146]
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
            _summary((("VCF",), 0, 0, None, 0, 0), (("unknown",), 0, 0, None, 0, 0)),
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
        pd.testing.assert_frame_equal(report.summary, _summary(((), 0, 0, None, 0, 0)))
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
    inputs = [((), _rsids(), 0, None, 0, 0), (("VCF",), rows.index, 1, 0.0, 1, 1)]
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
    summary.compared_count.array[1] = 0
    summary.concordance.array[1] = 1.0
    _overwrite(summary.index, 9)
    _overwrite(summary.columns)
    _overwrite(report.common_rsids(1))

    expected = _observations().astype({"genotype": "category"})
    pd.testing.assert_frame_equal(report.discrepant_positions(), expected.iloc[1:])
    pd.testing.assert_frame_equal(report.discrepant_genotypes(), expected.iloc[:1])
    pd.testing.assert_frame_equal(
        report.summary, _summary(((), 0, 0, None, 0, 0), (("VCF",), 2, 1, 0.0, 1, 1))
    )
    pd.testing.assert_index_equal(
        report.common_rsids(np.int64(1)), expected.index, exact=True
    )


@pytest.mark.parametrize(
    ("left", "right", "expected", "concordance"),
    [
        (None, "GA", "GA", None),
        ("AG", "GA", "AG", 1.0),
        ("AA", "GG", None, 0.0),
        ("DI", "ID", "DI", 1.0),
        ("A", "AA", None, None),
        ("12", "21", None, None),
        ("AAA", "CCC", None, None),
        ("--", "--", "--", None),
    ],
)
def test_allele_evidence_within_and_across_inputs(
    left: str | None, right: str, expected: str | None, concordance: float | None
) -> None:
    frame = create_snp_df(["rs1", "rs1"], ["X", "X"], [10, 10], [left, right])
    raw = SNPData(frame.astype({"genotype": "category"}), build=37)
    cleaned = deduplicate_rsids(raw, None).data
    inputs = [raw.with_frame(raw._frame.iloc[[i]]) for i in (0, 1)]
    merged, report = merge(inputs, return_report=True)
    merged_again = merge([merged, inputs[0]])
    for result in cleaned, merge([raw]), merged, merged_again:
        assert result._genotype_conflicted.tolist() == [expected is None]
        if expected is None:
            assert pd.isna(result.frame.at["rs1", "genotype"])
        else:
            assert result.frame.at["rs1", "genotype"] == expected
    assert report.summary.at[1, "genotype_discrepancy_count"] == int(expected is None)
    if concordance is None:
        assert report.summary.at[1, "compared_count"] == 0
        assert pd.isna(report.summary.at[1, "concordance"])
    else:
        assert report.summary.at[1, "compared_count"] == 1
        assert report.summary.at[1, "concordance"] == concordance


def test_duplicate_and_cross_input_conflicts_share_a_threshold() -> None:
    first = create_snp_df(
        ["rs1"] * 3 + ["rs2"], ["1"] * 4, [10] * 3 + [20], ["AA", "GG", "GG", "GA"]
    )
    added = create_snp_df(
        ["rs1"] * 4 + ["rs2"],
        ["1"] * 5,
        [10] * 4 + [20],
        [None, "AA", "GG", "TT", "CC"],
    )
    inputs = [SNPData(first, build=37), SNPData(build=37), SNPData(added, build=37)]
    for return_report in False, True:
        with pytest.raises(MergeError, match="genotype"):
            merge(inputs, discrepant_genotypes_threshold=2, return_report=return_report)
    plain = merge(inputs, discrepant_genotypes_threshold=3)
    result, report = merge(inputs, discrepant_genotypes_threshold=3, return_report=True)
    pd.testing.assert_frame_equal(plain._frame, result._frame)
    assert result._genotype_conflicted.tolist() == [True, True]
    assert report.summary.genotype_discrepancy_count.tolist() == [1, 0, 2]
    assert report.summary.compared_count.tolist() == [0, 0, 1]
    assert report.summary.at[2, "concordance"] == 0.0

    rows = report.discrepant_genotypes()
    assert rows.index.tolist() == ["rs1"] * 4 + ["rs2"]
    assert rows.input_index.tolist() == [0, 0, 2, 2, 2]
    assert rows.genotype.tolist() == ["AA"] * 4 + ["GA"]
    assert rows.genotype_added.tolist() == ["GG", "GG", "GG", "TT", "CC"]
    for i, expected in enumerate((rows.iloc[:2], rows.iloc[:0], rows.iloc[2:])):
        pd.testing.assert_frame_equal(
            report.discrepant_genotypes(input_index=i), expected
        )


def test_mismatched_coordinates_exclude_called_and_flagged_rows() -> None:
    first = create_snp_df(
        ["rs1", "rs2", "rs3", "rs4"], ["1"] * 4, [10] * 4, ["TT", None, None, "GG"]
    ).assign(
        phased=[True, False, False, False],
        phase_set=pd.array([11, None, None, None], dtype="Int64"),
        genotype_conflicted=[False, True, False, False],
    )
    added = create_snp_df(
        ["rs1", "rs2", "rs3", "rs4"],
        ["1", "1", "1", "X"],
        [11, 11, 11, 10],
        [None, "AA", "AA", "AA"],
    ).assign(genotype_conflicted=[True, False, False, False])
    inputs = [SNPData(frame, build=37) for frame in (first, added)]
    result, report = merge(inputs, discrepant_genotypes_threshold=1, return_report=True)
    assert result.frame.empty
    assert report.summary.common_count.tolist() == [0, 4]
    assert report.summary.position_discrepancy_count.tolist() == [0, 4]
    assert report.summary.compared_count.tolist() == [0, 0]
    assert report.discrepant_genotypes().empty


def test_selected_duplicates_cannot_overwrite_unselected_ids() -> None:
    first = create_snp_df(
        ["rs1", "rs2", "rs3"], ["1"] * 3, [10, 11, 12], [None, "GA", None]
    ).assign(phased=[False, True, False])
    added = create_snp_df(
        ["rs1", "rs1", "rs2", "rs3", "rs4", "rs4"],
        ["X"] * 4 + ["1", "1"],
        [18, 18, 19, 20, 21, 21],
        ["AA", "GG", "CT", "AA", "GG", "TT"],
    )
    inputs = [SNPData(frame, build=37) for frame in (first, added)]
    with pytest.raises(MergeError, match="genotype"):
        merge(inputs, chrom="X", discrepant_genotypes_threshold=1)
    result, report = merge(
        inputs, chrom="X", discrepant_genotypes_threshold=2, return_report=True
    )
    pd.testing.assert_frame_equal(result._frame, first)
    assert report.summary.common_count.tolist() == [0, 0]
    assert report.summary.genotype_discrepancy_count.tolist() == [0, 1]
    assert report.discrepant_genotypes().index.tolist() == ["rs1"]
    assert report.discrepant_positions().empty


def _reverse_mapping() -> FakeResources:
    block = {
        "original": {"seq_region_name": "1", "start": 21, "end": 23, "strand": 1},
        "mapped": {"seq_region_name": "1", "start": 10, "end": 12, "strand": -1},
    }
    return FakeResources(assembly_mapping_data={"1": {"mappings": [block]}})


def test_remapped_conflicts_preserve_original_observations() -> None:
    first = create_snp_df(["rs1", "rs2"], ["1", "1"], [10, 11], ["AA", "TT"])
    second = create_snp_df(["rs1"], ["1"], [10], ["GG"])
    added = create_snp_df(
        ["rs1", "rs2", "rs3", "rs3", "rs4", "rs4"],
        ["1"] * 6,
        [23, 22, 21, 21, 20, 20],
        ["TT", None, "GG", "GT", "AA", "CC"],
    ).assign(genotype_conflicted=[False, True, False, False, False, False])
    inputs = [
        SNPData(first, build=37),
        SNPData(second, build=37),
        SNPData(added, build=38),
    ]
    resources = _reverse_mapping()
    result, report = merge(
        inputs,
        resources=resources,
        discrepant_genotypes_threshold=2,
        return_report=True,
    )
    assert result.frame.index.tolist() == ["rs1", "rs2", "rs3"]
    assert result.frame.pos.tolist() == [10, 11, 12]
    assert result.frame.genotype.isna().all()
    assert result._genotype_conflicted.tolist() == [True, True, True]
    assert report.summary.genotype_discrepancy_count.tolist() == [0, 1, 1]
    assert report.summary.compared_count.tolist() == [0, 1, 0]
    rows = report.discrepant_genotypes(input_index=2)
    assert rows.index.tolist() == ["rs3"]
    assert rows.to_numpy().tolist() == [["1", 21, "GG", "1", 21, "GT", 2]]


def test_single_input_is_sorted_by_chromosome_and_position() -> None:
    frame = create_snp_df(
        ["rs3", "rs2", "rs1"], ["X", "1", "1"], [5, 11, 10], ["TT", "AG", "CC"]
    )
    result = merge([SNPData(frame, build=37)])
    pd.testing.assert_frame_equal(result.frame, frame.iloc[::-1])


@pytest.mark.parametrize("empty", [False, True])
def test_distinct_calls_at_the_same_position(empty: bool) -> None:
    frame = create_snp_df(["rs2", "rs1"], ["1", "1"], [10, 10], ["AG", "CC"])
    added = SNPData(frame, build=37)
    first = (
        SNPData(build=37)
        if empty
        else SNPData(frame.assign(genotype=[None, "CC"]), build=37)
    )
    result, report = merge([first, added, added], return_report=True)
    pd.testing.assert_frame_equal(result.frame.sort_index(), frame.sort_index())
    assert sorted(report.common_rsids(2)) == ["rs1", "rs2"]


def test_distinct_calls_at_the_same_position_after_remap() -> None:
    first = SNPData(
        create_snp_df(
            ["rs2", "rs1", "rs3"], ["1"] * 3, [10, 10, 11], ["AA", "CC", "TT"]
        ),
        build=37,
    )
    added = SNPData(
        create_snp_df(
            ["rs3", "rs2", "rs1"], ["1"] * 3, [22, 23, 23], ["AA", "TT", "GG"]
        ),
        build=38,
    )
    result, report = merge(
        [first, added, first], resources=_reverse_mapping(), return_report=True
    )
    pd.testing.assert_frame_equal(result.frame.sort_index(), first.frame.sort_index())
    assert result.frame.pos.tolist() == [10, 10, 11]
    common = report.common_rsids(2)
    assert sorted(common[:2]) == ["rs1", "rs2"]
    assert common[2:].tolist() == ["rs3"]


def test_matching_locations_after_remap_and_unplaced_row() -> None:
    first = create_snp_df(["rs1", "rs2"], ["1", "1"], [10, 11], ["AA", "GG"])
    added = create_snp_df(
        ["rs1", "rs1", "rs2"], ["1"] * 3, [23, 24, 21], ["TT", "CC", "CC"]
    )
    resources = _reverse_mapping()
    inputs = [SNPData(first, build=37), SNPData(added, build=38)]
    result, report = merge(inputs, resources=resources, return_report=True)
    pd.testing.assert_frame_equal(result.frame, first.iloc[:1])
    assert report.summary.compared_count.tolist() == [0, 1]
    assert report.summary.at[1, "concordance"] == 1
    assert report.discrepant_positions().to_numpy().tolist() == [
        ["1", 11, "GG", "1", 12, "GG", 1]
    ]


def test_selected_observations_can_dispute_an_unselected_id() -> None:
    first = create_snp_df(["rs1", "rs2"], ["1", "1"], [10, 20], [None, "GA"])
    inputs = [SNPData(first, build=37)] + [
        SNPData(create_snp_df(["rs1"], ["X"], [pos], [call]), build=37)
        for pos, call in ((10, "AA"), (10, "GG"), (11, "TT"))
    ]
    result, report = merge(inputs, chrom="X", return_report=True)
    pd.testing.assert_frame_equal(result.frame, first.iloc[1:])
    assert report.summary.common_count.tolist() == [0, 0, 1, 1]
    assert report.summary.genotype_discrepancy_count.tolist() == [0, 0, 0, 0]
    assert report.discrepant_genotypes().empty
    assert report.discrepant_positions().to_numpy().tolist() == [
        ["X", 10, "AA", "X", 11, "TT", 3]
    ]


def test_exclusion_survives_clean_sort_and_remap() -> None:
    raw = create_snp_df(["rs1", "rs1"], ["1", "1"], [10, 11], ["AA", "AA"])
    data = SNPData(raw, build=37)
    with pytest.raises(ValueError, match="rs1"):
        deduplicate_rsids(data, None)
    excluded = merge([data])
    assert excluded.frame.empty
    mapped = remap(clean(excluded).data.sort(), 38)
    result, report = merge(
        [SNPData(raw.iloc[:1], build=38), mapped], return_report=True
    )
    assert result.frame.empty
    assert report.discrepant_positions().empty


def test_compound_rsid_cannot_restore_an_excluded_marker() -> None:
    first = create_snp_df(["rs1", "rs1"], ["1", "1"], [10, 11], ["AA", "GG"])
    added = create_snp_df(["rs1,rs5", "rs2"], ["1", "1"], [10, 20], ["AA", "CT"])
    inputs = [SNPData(frame, build=37) for frame in (first, added)]
    result, report = merge(inputs, return_report=True)
    assert report.common_rsids(1).tolist() == ["rs1"]
    for data in result, merge(inputs):
        assert data.frame.index.tolist() == ["rs2"]
        assert list(clean(data).data.frame.itertuples(name=None)) == [
            ("rs2", "1", 20, "CT")
        ]


def test_inherited_exclusion_takes_precedence_over_new_observations() -> None:
    first = SNPData(create_snp_df(["rs1"], ["1"], [10], ["AA"]), build=37)
    moved = SNPData(create_snp_df(["rs1"], ["1"], [11], ["GG"]), build=37)
    excluded = merge([first, moved])
    raw = create_snp_df(["rs1"] * 3, ["1"] * 3, [10, 10, 12], ["AA", "TT", "GG"])
    result, report = merge(
        [SNPData(raw, build=37), excluded],
        discrepant_positions_threshold=1,
        discrepant_genotypes_threshold=1,
        return_report=True,
    )
    assert result.frame.empty
    assert report.discrepant_positions().empty
    assert report.discrepant_genotypes().empty


def test_first_input_dispute_is_reported_only_once_with_chromosome_selection() -> None:
    first = create_snp_df(["rs1", "rs1"], ["1", "X"], [10, 10], ["AA", "GA"])
    added = create_snp_df(["rs1"], ["X"], [11], ["TT"])
    inputs = [SNPData(frame, build=37) for frame in (first, added)]
    result, report = merge(inputs, chrom="X", return_report=True)
    assert result.frame.empty
    assert report.common_rsids(1).tolist() == ["rs1"]
    assert report.discrepant_positions().to_numpy().tolist() == [
        ["1", 10, "AA", "X", 10, "GA", 0],
    ]


@pytest.mark.parametrize("calls", [["AA"], ["AA", "AA"], ["AA", "GG"]])
def test_inherited_flag_and_original_calls_in_one_input(calls: list[str]) -> None:
    size = len(calls) + 1
    frame = create_snp_df(["rs1"] * size, ["X"] * size, [10] * size, [None, *calls])
    data = SNPData(
        frame.assign(genotype_conflicted=[True] + [False] * len(calls)), build=37
    )
    result, report = merge([data], discrepant_genotypes_threshold=2, return_report=True)
    assert result._genotype_conflicted.tolist() == [True]
    assert pd.isna(result.frame.at["rs1", "genotype"])
    if calls == ["AA", "GG"]:
        assert report.summary.genotype_discrepancy_count.tolist() == [1]
        assert report.discrepant_genotypes().to_numpy().tolist() == [
            ["X", 10, "AA", "X", 10, "GG", 0]
        ]
        for return_report in False, True:
            with pytest.raises(MergeError, match="genotype"):
                merge(
                    [data],
                    discrepant_genotypes_threshold=1,
                    return_report=return_report,
                )
    else:
        assert report.summary.genotype_discrepancy_count.tolist() == [0]
        assert report.discrepant_genotypes().empty


def test_chromosome_selection_keeps_distinct_calls_at_the_same_position() -> None:
    frame = create_snp_df(
        ["rs3", "rs2", "rs1"], ["X", "1", "1"], [10] * 3, ["TT", None, "CC"]
    )
    first = SNPData(frame, build=37)
    added = SNPData(frame.assign(chrom="1", genotype=["AA", "AG", "CC"]), build=37)
    result, report = merge(
        [first, SNPData(build=37), added], chrom="1", return_report=True
    )
    assert result.frame.chrom.tolist() == ["1", "1", "X"]
    assert result.frame.genotype.to_dict() == {"rs1": "CC", "rs2": "AG", "rs3": "TT"}
    assert sorted(report.common_rsids(2)) == ["rs1", "rs2"]
