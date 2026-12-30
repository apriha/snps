from __future__ import annotations

from typing import Literal

import numpy as np
import pandas as pd
import pytest

from snps.data import SNPData
from snps.exceptions import ResourceError
from snps.ops.remap import remap
from snps.resources import MappingBlock
from snps.results import RemapReport
from snps.testing import create_snp_df
from tests.support import FakeResources, default_provider_as
from tests.support.cases import generic_snps


def _block(
    start: int,
    end: int,
    mapped_start: int,
    mapped_end: int,
    *,
    strand: Literal[-1, 1] = 1,
    chrom: str = "1",
) -> MappingBlock:
    return {
        "original": {"seq_region_name": "1", "start": start, "end": end, "strand": 1},
        "mapped": {
            "seq_region_name": chrom,
            "start": mapped_start,
            "end": mapped_end,
            "strand": strand,
        },
    }


@pytest.mark.parametrize(
    ("complement", "calls"), [(True, ["TI", "TC"]), (False, ["AI", "AG"])]
)
def test_first_eligible_block_per_row(complement: bool, calls: list[str]) -> None:
    frame = create_snp_df(
        rsid=["rs3", "rs1", "rs1", "rs2", "rs4", "rs5", "rs6", "rs7", "rs8"],
        chrom=["3", "1", "1", "1", "1", "X", "1", "2", "1"],
        pos=[18, 10, 17, 9, 12, 8, 13, 18, 11],
        genotype=["AA", "AG", np.nan, "TT", np.nan, "DD", "GC", "GT", "AI"],
    )
    frame["phased"] = frame.pos == 10
    frame["genotype_conflicted"] = frame.genotype.isna()
    data = SNPData(
        frame, build=37, build_original=36, build_detected=True, source=("generic",)
    )
    before = frame.copy()
    blocks = [
        _block(9, 10, 90, 91, chrom="2"),
        _block(9, 10, 90, 99),
        _block(10, 12, 100, 102, strand=-1),
        _block(12, 13, 4, 5),
    ]
    resources = FakeResources(
        assembly_mapping_data={"1": {"mappings": blocks}, "3": {"mappings": []}}
    )
    with default_provider_as(resources):
        mapped = remap(data, 38, complement_bases=complement)
        result = remap(data, 38, complement_bases=complement, return_report=True)

    pd.testing.assert_frame_equal(frame, before)
    assert isinstance(result, tuple)
    reported, report = result
    assert isinstance(report, RemapReport)
    expected = create_snp_df(
        rsid=["rs6", "rs4", "rs8", "rs1"],
        chrom=["1"] * 4,
        pos=[5, 100, 101, 102],
        genotype=["GC", np.nan, *calls],
    )
    for placed in (mapped, reported):
        assert isinstance(placed, SNPData)
        assert (placed.build, placed.build_original) == (38, 36)
        assert placed.build_detected and placed.source == ("generic",)
        pd.testing.assert_frame_equal(placed.frame, expected)
        assert placed.phased.tolist() == [False, False, False, True]
        assert placed._genotype_conflicted.tolist() == [False, True, False, False]
    unplaced = before.iloc[[0, 2, 3, 5, 7]][["chrom", "pos", "genotype"]]
    unplaced.index = unplaced.index.astype("str")
    pd.testing.assert_frame_equal(report.unmapped, unplaced, check_index_type=True)


def test_nested_and_equal_start_blocks() -> None:
    frame = create_snp_df(
        [f"rs{i}" for i in range(1, 9)],
        ["1"] * 8,
        [9, 10, 11, 12, 13, 13, 14, 15],
        ["AA"] * 8,
    )
    blocks = [
        _block(11, 12, 41, 42),
        _block(12, 14, 90, 92, chrom="2"),
        _block(10, 13, 20, 23),
        _block(10, 14, 90, 99),
        _block(10, 14, 50, 54),
    ]
    resources = FakeResources(assembly_mapping_data={"1": {"mappings": blocks}})
    mapped = remap(SNPData(frame, build=37), 38, resources=resources)

    assert isinstance(mapped, SNPData)
    assert mapped.frame.index.tolist() == ["rs2", "rs5", "rs6", "rs3", "rs4", "rs7"]
    assert mapped.frame.pos.tolist() == [20, 23, 23, 41, 42, 54]


def test_offsets_at_position_limits() -> None:
    last = 2**32 - 1
    frame = create_snp_df(
        ["rs1", "rs2", "rs3"], ["1"] * 3, [last - 2, last - 1, last], ["A", "C", "T"]
    )
    blocks = [
        _block(last - 2, last - 2, 1, 1),
        _block(last - 1, last, last - 1, last, strand=-1),
    ]
    resources = FakeResources(assembly_mapping_data={"1": {"mappings": blocks}})
    mapped = remap(SNPData(frame, build=37), 38, resources=resources)

    assert isinstance(mapped, SNPData)
    expected = create_snp_df(
        ["rs1", "rs3", "rs2"], ["1"] * 3, [1, last - 1, last], ["A", "A", "G"]
    )
    pd.testing.assert_frame_equal(mapped.frame, expected)


@pytest.mark.parametrize(("strand", "target"), [(1, 2**32 + 1), (-1, 2**32), (-1, -1)])
def test_mapped_position_overflow(strand: Literal[-1, 1], target: int) -> None:
    frame = create_snp_df(["rs1"], ["1"], [1], ["AG"])
    block = _block(1, 1, target, target, strand=strand)
    resources = FakeResources(assembly_mapping_data={"1": {"mappings": [block]}})
    with pytest.raises(OverflowError):
        remap(SNPData(frame, build=37), 38, resources=resources)


@pytest.mark.parametrize(("source", "target"), [(0, 37), (37, 0), (39, 38), (36, 35)])
@pytest.mark.parametrize("return_report", [False, True])
def test_invalid_build(source: int, target: int, return_report: bool) -> None:
    with pytest.raises(ValueError, match="build"):
        remap(SNPData(build=source), target, return_report=return_report)


@pytest.mark.parametrize("return_report", [False, True])
def test_mapping_provider_errors_propagate(return_report: bool) -> None:
    def unavailable(source: str, target: str) -> None:
        assert (source, target) == ("NCBI36", "GRCh37")
        raise ResourceError("Unavailable map")

    with pytest.raises(ResourceError, match="Unavailable map"):
        remap(
            SNPData(generic_snps(), build=36),
            37,
            resources=FakeResources(assembly_mapping_data=unavailable),
            return_report=return_report,
        )


def test_empty_input_preserves_schema() -> None:
    data = SNPData(build=37)
    result = remap(data, 38, return_report=True)
    assert isinstance(result, tuple)
    mapped, report = result
    for placed in (mapped, remap(data, 38)):
        assert isinstance(placed, SNPData)
        assert placed.build == 38
        pd.testing.assert_frame_equal(placed.frame, data.frame)
    empty = data.frame
    empty.index = empty.index.astype("str")
    pd.testing.assert_frame_equal(report.unmapped, empty, check_index_type=True)


@pytest.mark.parametrize("target", [37, 38])
def test_placed_rows_are_independent(target: int) -> None:
    frame = generic_snps().iloc[[1, 0]].astype({"genotype": "category"})
    data = SNPData(frame, build=37)
    resources = FakeResources(
        assembly_mapping_data={"1": {"mappings": [_block(101, 102, 201, 202)]}}
    )
    result = remap(data, target, resources=resources, return_report=True)
    assert isinstance(result, tuple)
    mapped, report = result
    assert report.unmapped.empty
    for placed in (mapped, remap(data, target, resources=resources)):
        assert isinstance(placed, SNPData)
        assert placed.build == target
        if target == 37:
            pd.testing.assert_frame_equal(placed.frame, frame)
        else:
            assert placed.frame.pos.tolist() == [201, 202]

    output = mapped.frame
    output.pos.array[0] = 1
    mapped.phased.array[0] = True
    for index, value in ((output.index, "rs3"), (output.genotype.cat.categories, "GG")):
        labels = index.to_numpy(copy=False)
        labels.setflags(write=True)
        labels[0] = value
    assert not data.phased.any()
    pd.testing.assert_frame_equal(
        frame, generic_snps().iloc[[1, 0]].astype({"genotype": "category"})
    )


@pytest.mark.parametrize("call", ["AG", None])
def test_complement_categorical_genotype(call: str | None) -> None:
    frame = generic_snps().iloc[:1].assign(genotype=pd.Categorical([call]))
    resources = FakeResources(
        assembly_mapping_data={"1": {"mappings": [_block(101, 101, 1, 1, strand=-1)]}}
    )
    mapped = remap(SNPData(frame, build=37), 38, resources=resources)
    assert isinstance(mapped, SNPData)
    placed = mapped.frame
    assert placed.pos.tolist() == [1]
    assert (
        pd.isna(placed.genotype.iloc[0])
        if call is None
        else placed.genotype.iloc[0] == "TC"
    )


def test_unmapped_copies_inputs_and_outputs() -> None:
    frame = generic_snps().astype({"chrom": "category", "genotype": "category"})
    report = RemapReport(frame)
    for rows in (frame, report.unmapped):
        rows.pos.array[0] = 1
        for index, value in ((rows.index, "rs9"), (rows.chrom.cat.categories, "2")):
            labels = index.to_numpy(copy=False)
            labels.setflags(write=True)
            labels[0] = value
    expected = generic_snps().astype({"chrom": "category", "genotype": "category"})
    expected.index = expected.index.astype("str")
    pd.testing.assert_frame_equal(report.unmapped, expected, check_index_type=True)


@pytest.mark.parametrize("has_map", [False, True])
def test_no_placed_rows(has_map: bool) -> None:
    mappings = {"1": {"mappings": [_block(10, 12, 1, 3)]}} if has_map else {}
    resources = FakeResources(assembly_mapping_data=mappings)
    frame = generic_snps()
    data = SNPData(frame, build=37)
    result = remap(data, 38, resources=resources, return_report=True)
    assert isinstance(result, tuple)
    mapped, report = result
    for placed in (mapped, remap(data, 38, resources=resources)):
        assert isinstance(placed, SNPData)
        assert placed.build == 38 and not placed.valid
    frame.index = frame.index.astype("str")
    pd.testing.assert_frame_equal(report.unmapped, frame, check_index_type=True)


@pytest.mark.parametrize(
    ("source_strand", "target_strand", "opposite"),
    [
        pytest.param(1, 1, False, id="forward-forward"),
        pytest.param(-1, -1, False, id="reverse-reverse"),
        pytest.param(1, -1, True, id="forward-reverse"),
        pytest.param(-1, 1, True, id="reverse-forward"),
    ],
)
@pytest.mark.parametrize("complement_bases", [True, False])
@pytest.mark.parametrize("return_report", [True, False])
def test_remap_strand_pairs(
    source_strand: Literal[-1, 1],
    target_strand: Literal[-1, 1],
    opposite: bool,
    complement_bases: bool,
    return_report: bool,
) -> None:
    block = _block(317720, 317722, 501615, 501617, strand=target_strand)
    block["original"]["strand"] = source_strand
    resources = FakeResources(assembly_mapping_data={"1": {"mappings": [block]}})
    frame = create_snp_df(
        ["rs1", "rs2", "rs3"], ["1"] * 3, [317720, 317721, 317722], ["AG", "CT", np.nan]
    )
    frame["phased"] = [True, False, False]

    result = remap(
        SNPData(frame, build=37),
        38,
        resources=resources,
        complement_bases=complement_bases,
        return_report=return_report,
    )
    if return_report:
        assert isinstance(result, tuple)
        mapped, report = result
        assert report.unmapped.empty
    else:
        assert isinstance(result, SNPData)
        mapped = result

    # Offsets 0, 1, 2 add to 501615 on equal strands or subtract from 501617
    # on opposite strands. Complementing in allele order gives AG -> TC, CT -> GA.
    if opposite:
        rsids = ["rs3", "rs2", "rs1"]
        calls = [np.nan, "GA", "TC"] if complement_bases else [np.nan, "CT", "AG"]
        phased = [False, False, True]
    else:
        rsids = ["rs1", "rs2", "rs3"]
        calls = ["AG", "CT", np.nan]
        phased = [True, False, False]
    expected = create_snp_df(rsids, ["1"] * 3, [501615, 501616, 501617], calls)
    pd.testing.assert_frame_equal(mapped.frame, expected)
    assert mapped.phased.tolist() == phased
