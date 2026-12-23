from __future__ import annotations

import pandas as pd
import pytest

from snps.data import SNPData
from snps.ops.clean import clean, cleaning_steps

_Row = tuple[str, str, int, str | None]
_Call = tuple[str, str, int, str | None, bool, bool]


def _data(calls: list[_Call], categories: list[str] | None = None) -> SNPData:
    frame = pd.DataFrame(
        calls,
        columns=["rsid", "chrom", "pos", "genotype", "phased", "genotype_conflicted"],
    ).astype({"rsid": "str", "chrom": "string", "pos": "uint32", "genotype": "string"})
    if categories is not None:
        frame["genotype"] = pd.Categorical(frame["genotype"], categories=categories)
    return SNPData(frame.set_index("rsid"), build=37, build_detected=True)


def _rows(frame: pd.DataFrame) -> list[_Row]:
    return [
        (rsid, chrom, pos, None if pd.isna(gt) else gt)
        for rsid, chrom, pos, gt in frame[["chrom", "pos", "genotype"]].itertuples(
            name=None
        )
    ]


def _calls(data: SNPData) -> list[_Call]:
    return [
        (*row, phased, conflicted)
        for row, phased, conflicted in zip(
            _rows(data.frame), data.phased, data._genotype_conflicted, strict=True
        )
    ]


@pytest.mark.parametrize(
    ("chrom", "pos"), [("X", 7_500_000), ("Y", 7_500_000), ("MT", 100)]
)
@pytest.mark.parametrize("genotype", ["TT", "CG"])
@pytest.mark.parametrize("other", ["AG", None])
@pytest.mark.parametrize("target_first", [True, False])
def test_cleanup_only_affects_the_eligible_row(
    chrom: str, pos: int, genotype: str, other: str | None, target_first: bool
) -> None:
    target = ("rs1", chrom, pos, genotype, True, False)
    autosome = ("rs1", "1", 123, other, other is not None, other is None)
    marker = ("rs2", "Y", 8_500_000, "A", False, False)
    calls = [target, autosome, marker] if target_first else [autosome, target, marker]
    data = _data(calls)
    steps = cleaning_steps(deduplicate=False, par_rsids=None, sex_chrom="Y")
    result = clean(data, steps=steps)

    # The Y marker triggers cleanup. The autosome is ineligible even when diploid.
    # TT becomes unphased T before the marker on X/Y or after it on MT.
    expected = [autosome, marker]
    if genotype == "TT":
        expected.insert(
            2 if chrom == "MT" else 1, ("rs1", chrom, pos, "T", False, False)
        )
    assert _calls(result.data) == expected
    assert _calls(data) == calls
    assert result.duplicate.empty

    # C and G disagree, so the original call belongs only in its chromosome's report.
    removed = [target[:4]] if genotype == "CG" else []
    assert _rows(result.discrepant_xy) == (removed if chrom in ("X", "Y") else [])
    assert _rows(result.heterozygous_mt) == (removed if chrom == "MT" else [])


@pytest.mark.parametrize(("chrom", "pos"), [("X", 7_500_000), ("MT", 100)])
@pytest.mark.parametrize("categories", [["TT"], ["TT", "T"]])
def test_cleanup_after_selecting_a_later_phased_duplicate(
    chrom: str, pos: int, categories: list[str]
) -> None:
    first = ("rs1", chrom, pos, "TT", False, False)
    later = ("rs1", chrom, pos, "TT", True, False)
    data = _data([first, later], categories)
    result = clean(data)

    # The phased TT wins the tie. Its two identical alleles reduce to one unphased T.
    assert _rows(result.duplicate) == [first[:4]]
    assert _calls(result.data) == [("rs1", chrom, pos, "T", False, False)]
    assert result.discrepant_xy.empty
    assert result.heterozygous_mt.empty
    assert _calls(data) == [first, later]
