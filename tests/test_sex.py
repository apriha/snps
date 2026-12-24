from __future__ import annotations

import pandas as pd

from snps.data import SNPData
from snps.ops.sex import determine_sex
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

    assert determine_sex(data) == "Female"
    assert determine_sex(data, chrom="Y") == "Male"
    assert data.sex == "Female"
    assert determine_sex(data, heterozygous_x_snps_threshold=0.5) == "Male"
    assert determine_sex(data, chrom="Y", y_snps_not_null_threshold=0.5) == "Female"
    assert determine_sex(data, chrom="XY") == ""
    pd.testing.assert_frame_equal(data.frame, before)
