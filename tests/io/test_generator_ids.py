from __future__ import annotations

import pandas as pd
import pytest

from snps.constants import BUILD_MARKER_SNPS
from snps.io.generator import SyntheticSNPGenerator


@pytest.mark.parametrize("inject_build_markers", [False, True])
def test_generate_snps_skips_reserved_ids(
    monkeypatch: pytest.MonkeyPatch, inject_build_markers: bool
) -> None:
    # Before reserving small IDs, the same seed gives the five ordinary rows.
    ordinary = SyntheticSNPGenerator(37, 47).generate_snps(
        num_snps=5, chromosomes=["2"], inject_build_markers=False
    )
    monkeypatch.setitem(
        BUILD_MARKER_SNPS,
        "rs2",
        {"chrom": "2", 36: 123_455, 37: 123_456, 38: 123_457},
    )
    monkeypatch.setitem(
        BUILD_MARKER_SNPS,
        "rs3",
        {"chrom": "X", 36: 234_566, 37: 234_567, 38: 234_568},
    )
    monkeypatch.setitem(
        BUILD_MARKER_SNPS,
        "rs6",
        {"chrom": "2", 36: 345_677, 37: 345_678, 38: 345_679},
    )

    result = SyntheticSNPGenerator(37, 47).generate_snps(
        num_snps=5, chromosomes=["2"], inject_build_markers=inject_build_markers
    )

    # After rs1, skip rs2 and rs3 (even though X is omitted), then skip rs6.
    ordinary.index = pd.Index(
        ["rs1", "rs4", "rs5", "rs7", "rs8"], name=ordinary.index.name
    )
    # Only rs2 and rs6 are on chromosome 2. Use their build 37 positions.
    markers = {"rs2": 123_456, "rs6": 345_678} if inject_build_markers else {}
    assert result.index.is_unique
    for rsid, position in markers.items():
        assert result.loc[rsid, "chrom"] == "2"
        assert result.loc[rsid, "pos"] == position
    pd.testing.assert_frame_equal(result.drop(index=list(markers)), ordinary)
