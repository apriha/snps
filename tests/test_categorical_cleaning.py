from __future__ import annotations

import pandas as pd
import pytest

from snps.data import SNPData
from snps.ops.clean import deduplicate_mt, deduplicate_xy


@pytest.mark.parametrize(
    ("chrom", "pos", "report"),
    [
        pytest.param("MT", 100, "heterozygous_mt", id="mt"),
        pytest.param("X", 7_500_000, "discrepant_xy", id="x-between-pars"),
    ],
)
@pytest.mark.parametrize(
    "categories",
    [
        pytest.param(("TT",), id="add-t"),
        pytest.param(("TT", "T"), id="existing-t"),
    ],
)
def test_shorten_categorical_homozygote(
    chrom: str, pos: int, report: str, categories: tuple[str, ...]
) -> None:
    frame = pd.DataFrame(
        {
            "chrom": pd.Categorical([chrom], ordered=True),
            "pos": pd.array([pos], dtype="uint32"),
            "genotype": pd.Categorical(["TT"], categories=categories),
        },
        index=pd.Index(["rs1"], name="rsid", dtype="str"),
    )
    original = frame.copy(deep=True)
    data = SNPData(frame, build=37, build_detected=True)

    # snps records MT as a one-copy call. X at 7,500,000 is between GRCh37 PARs.
    # Both alleles agree, so cleanup shortens TT to T and keeps the row for rs1.
    cleanup = deduplicate_mt if chrom == "MT" else deduplicate_xy
    result = cleanup(data, None)

    cleaned = result.data.frame
    pd.testing.assert_frame_equal(
        cleaned.drop(columns="genotype"), original.drop(columns="genotype")
    )
    assert cleaned["genotype"].tolist() == ["T"]
    assert set(cleaned["genotype"].cat.categories) == {"TT", "T"}
    assert not result.data.phased.any()
    assert result.reports[report].empty
    pd.testing.assert_frame_equal(data.frame, original)
    pd.testing.assert_frame_equal(frame, original)
