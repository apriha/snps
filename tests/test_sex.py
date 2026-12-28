from __future__ import annotations

import pandas as pd
import pytest

from snps import SNPs
from snps.data import Sex, SNPData
from snps.testing import create_snp_df


def test_sex_thresholds_include_no_calls_and_favor_x() -> None:
    frame = create_snp_df(
        ["rs1", "rs2", "rs3", "rs4"],
        ["X", "X", "Y", "Y"],
        [1, 2, 3, 4],
        ["AC", None, "G", None],
    ).astype({"chrom": "category", "genotype": "category"})
    before = frame.copy()
    data = SNPData(frame)

    assert data.determine_sex() is Sex.FEMALE
    assert data.determine_sex(chrom="Y") is Sex.MALE
    assert data.sex is Sex.FEMALE
    assert data.determine_sex(heterozygous_x_threshold=0.5) is Sex.MALE
    assert data.determine_sex(chrom="Y", y_not_null_threshold=0.5) is Sex.FEMALE
    assert data.determine_sex(chrom="XY") is None
    pd.testing.assert_frame_equal(data.frame, before)


def test_missing_chromosome_selector() -> None:
    sample = SNPs(b"rsid,chromosome,position,genotype\nrs1,X,5000000,AG\n")
    assert SNPData().determine_sex(chrom=pd.NA) is None
    assert SNPData(sample.snps).determine_sex(chrom=pd.NA) is None
    assert SNPs().determine_sex(chrom=pd.NA) == ""
    with pytest.raises(TypeError):
        sample.determine_sex(chrom=pd.NA)


def test_x_counts_rows_by_label_without_a_known_build() -> None:
    frame = create_snp_df(
        ["rs1", "rs2", "rs3", "rs4", "rs5"],
        ["X", "X", "X", "X", "PAR"],
        [100_000, 100_000, 5_000_000, 6_000_000, 100_000],
        ["ID", "II", "D", None, "AG"],
    ).astype({"genotype": "string"})
    data = SNPData(frame)

    # Only ID is mixed among the four X rows, including both at position 100,000.
    assert data.determine_sex(heterozygous_x_threshold=0.25) is Sex.MALE
    assert data.determine_sex(heterozygous_x_threshold=0.2) is Sex.FEMALE


def test_uncalled_x_falls_back_to_a_low_y_call_rate() -> None:
    frame = create_snp_df(
        ["rs1", "rs2", "rs3", "rs4", "rs5"],
        ["X", "Y", "Y", "Y", "Y"],
        [1, 2, 3, 4, 5],
        [None, "G", None, None, None],
    )
    assert SNPData(frame).sex is Sex.FEMALE


@pytest.mark.parametrize("threshold", [-0.01, 1.01, float("nan"), float("inf")])
def test_both_sex_thresholds_must_be_probabilities(threshold: float) -> None:
    data = SNPData()
    with pytest.raises(ValueError):
        data.determine_sex(chrom="Y", heterozygous_x_threshold=threshold)
    with pytest.raises(ValueError):
        data.determine_sex(y_not_null_threshold=threshold)


def test_snps_uses_uncalled_x_for_cleanup_and_estimation() -> None:
    sample = SNPs(
        b"rsid,chromosome,position,genotype\n"
        b"rs1,X,5000000,--\n"
        b"rs2,Y,5000001,AG\n"
        b"rs3,Y,5000002,--\n"
        b"rs4,Y,5000003,--\n"
        b"rs5,Y,5000004,--\n"
    )
    assert sample.discrepant_XY.index.tolist() == ["rs2"]
    assert sample.snps["genotype"].isna().all()
    assert type(sample.sex) is str
    assert sample.sex == sample.summary["sex"] == "Male"
    assert type(sample.determine_sex(chrom="Y")) is str
    assert sample.determine_sex(chrom="Y") == "Female"
    assert sample.determine_sex(chrom="XY") == ""
    assert sample.determine_sex(-0.1) == "Female"
    assert sample.determine_sex(0.03, -0.1, "Y") == "Male"
