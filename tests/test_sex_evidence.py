from __future__ import annotations

from snps.data import Sex, SNPData
from snps.ops.clean import clean
from snps.testing import create_snp_df


def _sample(x: list[str | None], y: list[str | None]) -> SNPData:
    calls = x + y
    frame = create_snp_df(
        [f"rs{i + 1}" for i in range(len(calls))],
        ["X"] * len(x) + ["Y"] * len(y),
        [5_000_000 + i for i in range(len(calls))],
        calls,
    )
    return SNPData(frame, build=37, build_detected=True)


def test_absent_x_allows_y_fallback() -> None:
    data = _sample([], ["A", None, None, None])
    # X is absent. The only estimate comes from Y with 1/4 called, below 30%.
    assert data.determine_sex() is None
    assert data.sex is Sex.FEMALE


def test_absent_y_has_no_estimate_despite_x_call() -> None:
    data = _sample(["AG"], [])
    # Y is absent. The single X call is mixed, so 1/1 exceeds 3%.
    assert data.determine_sex(chrom="Y") is None
    assert data.sex is Sex.FEMALE


def test_no_calls_on_either_chromosome() -> None:
    data = _sample([None], [None])
    # Neither chromosome has the one call needed for an estimate.
    assert data.determine_sex(chrom="X") is None
    assert data.determine_sex(chrom="Y") is None
    assert data.sex is None


def test_threshold_ties_and_x_precedence() -> None:
    data = _sample(["AG"] * 3 + [None] * 97, ["A"] * 30 + [None] * 70)
    # 3/100 mixed X and 30/100 called Y both tie. X takes precedence.
    assert data.determine_sex(chrom="X") is Sex.MALE
    assert data.determine_sex(chrom="Y") is Sex.FEMALE
    assert data.sex is Sex.MALE


def test_just_above_thresholds_and_x_precedence() -> None:
    data = _sample(["AG"] * 3 + [None] * 96, ["A"] * 30 + [None] * 69)
    # 3/99 exceeds 3% and 30/99 exceeds 30%. X again takes precedence.
    assert data.determine_sex(chrom="X") is Sex.FEMALE
    assert data.determine_sex(chrom="Y") is Sex.MALE
    assert data.sex is Sex.FEMALE


def test_uncalled_x_allows_y_fallback_but_preserves_y_calls() -> None:
    data = _sample([None], ["AG", "CC"])
    # X has no call. Y has 2/2 called, above 30%, so it supplies the estimate.
    assert data.determine_sex(chrom="X") is None
    assert data.sex is Sex.MALE

    # Only X can trigger cleanup, so both Y genotypes survive unchanged.
    result = clean(data)
    assert result.discrepant_xy.empty
    assert result.data.frame.loc[["rs2", "rs3"], "genotype"].tolist() == ["AG", "CC"]
