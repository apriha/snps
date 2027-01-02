"""Conflict handling for duplicate and merged genotype calls."""

from __future__ import annotations

import pandas as pd
import pytest

from snps.data import SNPData
from snps.ops.clean import deduplicate_rsids
from snps.ops.merge import MergeError, merge
from snps.testing import create_snp_df


def _data(*calls: tuple[int, str | None], phase_set: int | None = None) -> SNPData:
    """Use each marker number as its position on chromosome 1."""
    frame = create_snp_df(
        [f"rs{pos}" for pos, _ in calls],
        ["1"] * len(calls),
        [pos for pos, _ in calls],
        [call for _, call in calls],
    )
    if phase_set is not None:
        frame["phased"] = True
        frame["phase_set"] = pd.array([phase_set] * len(calls), dtype="Int64")
    return SNPData(frame, build=37, source=("unknown",))


def _assert_conflict(data: SNPData) -> None:
    assert pd.isna(data.frame.at["rs1", "genotype"])
    assert data._genotype_conflicted.tolist() == [True]


@pytest.mark.parametrize(
    "calls",
    [
        ("AA", "GG", "AA"),
        ("GG", "AA", "AA"),
        ("AA", "AA", "GG"),
        ("AA", "GG", None),
    ],
)
def test_conflict_survives_later_calls(calls: tuple[str, str, str | None]) -> None:
    # AA and GG disagree in every order, even with a final no-call.
    _assert_conflict(merge([_data((1, call)) for call in calls]))


def test_two_agreeing_calls_fill_a_no_call() -> None:
    # Only AA is observed, twice.
    result = merge([_data((1, None)), _data((1, "AA")), _data((1, "AA"))])
    assert result.frame.at["rs1", "genotype"] == "AA"
    assert result._genotype_conflicted.tolist() == [False]


@pytest.mark.parametrize("incoming", [False, True])
def test_precleaned_conflict_survives_an_agreeing_call(incoming: bool) -> None:
    # Cleaning already found AA versus GG. Later calls add no new disagreement.
    conflict = deduplicate_rsids(_data((1, "AA"), (1, "GG")), None).data
    call = _data((1, "AA"))
    inputs = [call, conflict, call] if incoming else [conflict, call]
    result, report = merge(inputs, return_report=True)
    _assert_conflict(result)
    assert report.summary["genotype_discrepancy_count"].tolist() == [0] * len(inputs)
    assert report.summary["compared_count"].tolist() == [0] * len(inputs)
    assert report.discrepant_genotypes().empty


def test_self_merge_preserves_conflict_and_phase() -> None:
    # The same rows repeat the existing conflict and the same ordered GA call.
    frame = create_snp_df(["rs1", "rs2"], ["1", "1"], [1, 2], [None, "GA"])
    frame["genotype_conflicted"] = [True, False]
    frame["phased"] = [False, True]
    frame["phase_set"] = pd.array([None, 11], dtype="Int64")
    data = SNPData(frame, build=37, source=("unknown",))
    result = merge([data, data])
    pd.testing.assert_frame_equal(result.frame, data.frame)
    assert result._genotype_conflicted.tolist() == [True, False]
    assert result.phased.tolist() == [False, True]
    pd.testing.assert_series_equal(result._frame["phase_set"], frame["phase_set"])


def test_phased_conflict_clears_phase_and_phase_set() -> None:
    # With REF A and ALT G, 0|1:11 conflicts with 1|1:22. 1|0:33 cannot restore it.
    inputs = [
        _data((1, "AG"), phase_set=11),
        _data((1, "GG"), phase_set=22),
        _data((1, "GA"), phase_set=33),
    ]
    for result in (merge(inputs), merge(inputs, return_report=True)[0]):
        _assert_conflict(result)
        assert result.phased.tolist() == [False]
        if "phase_set" in result._frame:
            assert pd.isna(result._frame.at["rs1", "phase_set"])


def test_first_input_duplicate_conflict_counts_once() -> None:
    # Two observations explain one conflict, with no prior input to compare.
    raw = _data((1, "AA"), (1, "GG"))
    result, report = merge([raw], discrepant_genotypes_threshold=2, return_report=True)
    _assert_conflict(result)
    assert report.summary.at[0, "common_count"] == 0
    assert report.summary.at[0, "compared_count"] == 0
    assert pd.isna(report.summary.at[0, "concordance"])
    assert report.summary.at[0, "genotype_discrepancy_count"] == 1
    details = report.discrepant_genotypes(input_index=0)
    assert details.index.tolist() == ["rs1"]
    assert details.to_numpy().tolist() == [["1", 1, "AA", "1", 1, "GG", 0]]
    with pytest.raises(MergeError):
        merge([raw], discrepant_genotypes_threshold=1)


def test_common_and_compared_counts_use_accumulated_calls() -> None:
    inputs = [
        _data((1, "AA"), (2, "CT")),
        _data((1, "AA"), (3, "GG")),
        _data((1, "TT"), (2, None), (3, "GG")),
        _data((4, "AC")),
    ]
    _, report = merge(inputs, return_report=True)
    # Input 1 matches rs1. Input 2 shares three, but rs2 is missing, rs1
    # differs and rs3 matches. Inputs 0 and 3 have no overlap.
    expected = pd.DataFrame(
        {
            "source": [("unknown",)] * 4,
            "common_count": [0, 1, 3, 0],
            "compared_count": [0, 1, 2, 0],
            "concordance": pd.array([None, 1.0, 0.5, None], dtype="Float64"),
            "position_discrepancy_count": [0, 0, 0, 0],
            "genotype_discrepancy_count": [0, 0, 1, 0],
        },
        index=pd.Index(range(4), name="input_index"),
    )
    pd.testing.assert_frame_equal(report.summary, expected)
