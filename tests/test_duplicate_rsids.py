from __future__ import annotations

from itertools import permutations

import pandas as pd
import pytest

from snps.data import SNPData
from snps.ops.clean import clean, deduplicate_rsids
from snps.testing import create_snp_df

Call = tuple[str | None, bool]
MISSING: Call = (None, False)


def _at_one_site(*calls: Call) -> SNPData:
    n = len(calls)
    frame = create_snp_df(["rs1"] * n, ["1"] * n, [10] * n, [gt for gt, _ in calls])
    frame.index = frame.index.astype("str")
    return SNPData(frame.assign(phased=[phased for _, phased in calls]))


def _assert_flags(data: SNPData, flags: list[bool]) -> None:
    pd.testing.assert_series_equal(
        data._genotype_conflicted,
        pd.Series(flags, index=data.frame.index, dtype=bool),
        check_names=False,
    )


@pytest.mark.parametrize(
    ("calls", "expected", "conflicted"),
    [
        # No allele evidence leaves an ordinary no-call.
        ((MISSING, MISSING), MISSING, False),
        # GA is the only observed spelling, so it survives unchanged.
        ((MISSING, ("GA", False)), ("GA", False), False),
        # Both spellings occur unphased, so the smaller one wins.
        ((("GA", False), MISSING, ("AG", False)), ("AG", False), False),
        # Only GA asserts an order.
        ((("GA", True), MISSING, ("AG", False)), ("GA", True), False),
        # Opposite orders agree on the alleles but lose phase.
        ((("GA", True), MISSING, ("AG", True)), ("AG", False), False),
        # TT contradicts both spellings of AG, suppressing the call and phase.
        ((("GA", True), MISSING, ("AG", False), ("TT", False)), MISSING, True),
    ],
)
def test_all_input_orders(
    calls: tuple[Call, ...], expected: Call, conflicted: bool
) -> None:
    for order in permutations(calls):
        source = _at_one_site(*order)
        result = clean(source, steps=(deduplicate_rsids,))
        pd.testing.assert_frame_equal(result.data.frame, _at_one_site(expected).frame)
        assert list(result.data.phased) == [expected[1]]
        _assert_flags(result.data, [conflicted])

        # Only an agreement has a representative to omit from the report.
        reported = list(range(len(order)))
        if not conflicted:
            reported.remove([gt for gt, _ in order].index(expected[0]))
        pd.testing.assert_frame_equal(result.duplicate, source.frame.iloc[reported])


@pytest.mark.parametrize(("chrom", "pos"), [("2", 10), ("1", 11)])
def test_same_rsid_at_different_coordinates(chrom: str, pos: int) -> None:
    # Agreement on alleles cannot resolve a different chromosome or base.
    frame = create_snp_df(["rs1", "rs1"], ["1", chrom], [10, pos], ["AG", "AG"])
    frame.index = frame.index.astype("str")
    raw = SNPData(frame.assign(phased=False))
    pd.testing.assert_frame_equal(raw.frame, frame)
    with pytest.raises(ValueError, match=r"(?i)coordinate|chrom|position|rs1"):
        clean(raw)


def test_distinct_rsids_at_one_site_and_repeated_cleaning() -> None:
    frame = create_snp_df(
        ["rs1", "rs1", "rs2"], ["1"] * 3, [10] * 3, ["GA", "TT", "AC"]
    ).astype({"chrom": pd.CategoricalDtype(ordered=True), "genotype": "category"})
    frame.index = frame.index.astype("str")
    source = SNPData(frame.assign(phased=[True, False, True]))
    first = clean(source, steps=(deduplicate_rsids,))
    # Only rs1 conflicts. The independent phased AC call survives at base 10.
    assert list(first.data.frame.index) == ["rs1", "rs2"]
    assert pd.isna(first.data.frame.at["rs1", "genotype"])
    assert first.data.frame.at["rs2", "genotype"] == "AC"
    assert list(first.data.phased) == [False, True]
    _assert_flags(first.data, [True, False])
    pd.testing.assert_frame_equal(first.duplicate, source.frame.iloc[:2])

    # Both IDs are now unique, so nothing new is removed.
    again = clean(first.data, steps=(deduplicate_rsids,))
    pd.testing.assert_frame_equal(again.data.frame, first.data.frame)
    assert list(again.data.phased) == [False, True]
    _assert_flags(again.data, [True, False])
    pd.testing.assert_frame_equal(again.duplicate, first.data.frame.iloc[:0])


@pytest.mark.parametrize("later", [("GA", True), MISSING])
def test_prior_conflict_dominates_either_input_order(later: Call) -> None:
    prior = clean(_at_one_site(("GA", True), ("TT", False))).data
    # Neither a matching observation nor a no-call resolves GA versus TT.
    for frames in permutations((prior._frame, _at_one_site(later)._frame)):
        combined = SNPData(pd.concat(frames))
        result = clean(combined)
        pd.testing.assert_frame_equal(result.data.frame, _at_one_site(MISSING).frame)
        assert list(result.data.phased) == [False]
        _assert_flags(result.data, [True])
        pd.testing.assert_frame_equal(result.duplicate, combined.frame)


def test_sort_and_filter_follow_rows_with_repeated_ids() -> None:
    prior = clean(_at_one_site(("GA", True), ("TT", False))).data
    other = create_snp_df(["rs2", "rs1"], ["1", "1"], [20, 5], ["AC", "GA"])
    other.index = other.index.astype("str")
    observations = SNPData(other.assign(phased=[False, True]))
    raw = SNPData(pd.concat([prior._frame, observations._frame]))
    # The conflict belongs to base 10, even with another raw rs1 at base 5.
    _assert_flags(raw, [True, False, False])
    ordered = raw.sort()
    assert list(ordered.frame["pos"]) == [5, 10, 20]
    _assert_flags(ordered, [False, True, False])
    subset = ordered.with_frame(ordered._frame.iloc[[1, 0]])
    _assert_flags(subset, [True, False])
    assert list(subset.phased) == [False, True]
