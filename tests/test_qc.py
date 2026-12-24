from __future__ import annotations

import logging

import pandas as pd
import pytest

from snps import SNPs
from snps.data import SNPData
from snps.ops.qc import quality_control
from snps.results import QCResult
from tests.support import (
    FakeResources,
    chip_clusters_df,
    default_provider_as,
    low_quality_snps_df,
)
from tests.support.cases import generic_snps, mixed_phase_snps


@pytest.fixture
def resources() -> FakeResources:
    return FakeResources(
        chip_clusters=chip_clusters_df(), low_quality_snps=low_quality_snps_df()
    )


def test_quality_control_preserves_metadata_and_row_flags(
    resources: FakeResources,
) -> None:
    frame = mixed_phase_snps()
    frame["genotype_conflicted"] = frame.genotype.isna()
    before = frame.copy()
    data = SNPData(
        frame, build=37, build_detected=True, build_original=36, source=("23andMe",)
    )
    result = quality_control(data, resources=resources)

    pd.testing.assert_frame_equal(data._frame, before)
    assert result.cluster == "c1"
    assert result.chip == "HTS iSelect HD"
    assert result.chip_version == "v4"
    assert result.data.source == ("23andMe",)
    assert (result.data.build, result.data.build_original) == (37, 36)
    assert result.data.build_detected
    pd.testing.assert_frame_equal(result.data._frame, before.drop(["rs4", "rs6"]))
    expected = before.loc[["rs4", "rs6"], ["chrom", "pos", "genotype"]]
    expected.index = expected.index.astype("str")
    pd.testing.assert_frame_equal(result.low_quality, expected, check_index_type=True)

    overlap = result.overlap
    pd.testing.assert_index_equal(
        overlap.index, pd.Index(["c1", "c3", "c4", "c5", "v5"], name="cluster_id")
    )
    assert overlap.dtypes.astype(str).to_dict() == {
        "company_composition": "str",
        "chip_base_deduced": "str",
        "snps_in_cluster": "int64",
        "snps_in_common": "int64",
        "overlap_with_cluster": "float64",
        "overlap_with_self": "float64",
    }
    c1 = overlap.loc["c1"]
    assert c1.tolist() == ["23andMe-v4", "HTS iSelect HD", 8, 8, 1.0, 1.0]


@pytest.mark.parametrize(("rows", "loci"), [(6, 8), (8, 6), (0, 8)])
def test_both_overlap_fractions_must_exceed_threshold(rows: int, loci: int) -> None:
    data = SNPData(generic_snps().iloc[:rows], build=37)
    with default_provider_as(
        FakeResources(chip_clusters=chip_clusters_df().iloc[:loci])
    ):
        result = quality_control(data, cluster_overlap_threshold=0.75)
    assert (result.cluster, result.chip, result.chip_version) == (None, None, None)
    pd.testing.assert_frame_equal(result.data._frame, data._frame)
    expected = data.frame.iloc[:0]
    expected.index = expected.index.astype("str")
    pd.testing.assert_frame_equal(result.low_quality, expected, check_index_type=True)
    assert result.overlap.at["c1", "snps_in_common"] == min(rows, loci)
    if rows == 0:
        assert result.overlap.overlap_with_self.isna().all()


def test_quality_control_requires_build_37() -> None:
    with pytest.raises(ValueError, match="build 37"):
        quality_control(SNPData(generic_snps(), build=38))


def test_cluster_and_chip_are_available_during_source_warning(
    resources: FakeResources, caplog: pytest.LogCaptureFixture
) -> None:
    snps = SNPs("tests/input/generic.csv", resources=resources)

    def add_chip_details(record: logging.LogRecord) -> bool:
        record.cluster = snps.cluster
        record.chip = snps.chip
        return True

    with caplog.filtering(add_chip_details):
        snps.compute_cluster_overlap()

    (warning,) = caplog.records
    assert (warning.name, warning.levelno) == ("snps.snps", logging.WARNING)
    assert (warning.cluster, warning.chip) == ("c1", "HTS iSelect HD")


def test_custom_threshold_match_survives_later_miss() -> None:
    resources = FakeResources(
        chip_clusters=chip_clusters_df().iloc[:6],
        low_quality_snps=low_quality_snps_df(),
    )
    snps = SNPs("tests/input/23andme.txt", resources=resources)
    snps.compute_cluster_overlap(0.7)
    snps.compute_cluster_overlap()
    assert (snps.cluster, snps.chip, snps.chip_version) == (
        "c1",
        "HTS iSelect HD",
        "v4",
    )
    assert snps.low_quality.index.tolist() == ["rs4", "rs6"]


@pytest.mark.parametrize(
    ("threshold", "retained", "removed"),
    [(0.95, [101], [104, 104]), (1.0, [101, 104, 104], [])],
)
def test_qc_keeps_independent_rows_with_repeated_rsids(
    threshold: float, retained: list[int], removed: list[int]
) -> None:
    frame = (
        generic_snps()
        .iloc[[0, 3, 3]]
        .astype({"chrom": "category", "genotype": "category"})
    )
    frame.index = pd.Index(["rs1"] * 3, name="rsid")
    resources = FakeResources(
        chip_clusters=chip_clusters_df(pos=(101, 104), length=2),
        low_quality_snps=low_quality_snps_df(),
    )
    result = quality_control(
        SNPData(frame, build=37),
        cluster_overlap_threshold=threshold,
        resources=resources,
    )
    kept = result.data.frame
    assert kept.pos.tolist() == retained
    assert result.low_quality.pos.tolist() == removed
    kept["pos"].array[0] = 200
    for index, value in ((kept.index, "rs2"), (kept.genotype.cat.categories, "AG")):
        labels = index.to_numpy(copy=False)
        labels.setflags(write=True)
        labels[0] = value
    assert frame.pos.tolist() == [101, 104, 104]
    assert frame.index.tolist() == ["rs1"] * 3
    assert frame.genotype.tolist() == ["AA", "TT", "TT"]


def test_qc_reports_copy_inputs_and_outputs(resources: FakeResources) -> None:
    original = quality_control(SNPData(generic_snps(), build=37), resources=resources)
    low_quality = original.low_quality
    overlap = original.overlap
    result = QCResult(
        original.data,
        low_quality,
        original.cluster,
        original.chip,
        original.chip_version,
        overlap,
    )
    for removed, counts in (
        (low_quality, overlap),
        (result.low_quality, result.overlap),
    ):
        removed["pos"].array[0] = 300
        counts["snps_in_common"].array[0] = 0
        labels = counts.index.to_numpy(copy=False)
        labels.setflags(write=True)
        labels[0] = "other"
    pd.testing.assert_frame_equal(result.low_quality, original.low_quality)
    pd.testing.assert_frame_equal(result.overlap, original.overlap)
