from __future__ import annotations

from itertools import permutations

import pandas as pd
import pytest

from snps.data import SNPData
from snps.ops.merge import MergeError, merge
from snps.testing import create_snp_df


def _data(*rows: tuple[str, str, int, str | None]) -> SNPData:
    frame = create_snp_df(
        [rsid for rsid, _, _, _ in rows],
        [chrom for _, chrom, _, _ in rows],
        [pos for _, _, pos, _ in rows],
        [call for _, _, _, call in rows],
    )
    return SNPData(frame, build=37, source=("unknown",))


def _check_position_only_thresholds(inputs: list[SNPData]) -> None:
    for return_report in (False, True):
        with pytest.raises(MergeError):
            merge(inputs, discrepant_positions_threshold=1, return_report=return_report)
        merge(inputs, discrepant_genotypes_threshold=1, return_report=return_report)


@pytest.mark.parametrize(
    "calls", tuple(permutations(((10, "AA"), (11, "GG"), (11, "TT"))))
)
def test_disputed_position_in_any_order(calls: tuple[tuple[int, str], ...]) -> None:
    inputs = [_data(("rs1", "1", pos, call)) for pos, call in calls]
    assert merge(inputs).frame.empty
    result, report = merge(inputs, return_report=True)
    assert result.frame.empty

    # Even when both calls at 11 come first, the observation at 10 rules them out.
    changed = 2 if calls[0][0] == calls[1][0] else 1
    assert list(report.discrepant_positions().itertuples(name=None)) == [
        ("rs1", "1", *calls[0], "1", *calls[changed], changed),
    ]
    assert report.discrepant_genotypes().empty
    summary = report.summary
    assert summary["common_count"].tolist() == [0, 1, 1]
    assert summary["position_discrepancy_count"].tolist() == (
        [0, 0, 1] if changed == 2 else [0, 1, 0]
    )
    assert summary["genotype_discrepancy_count"].tolist() == [0, 0, 0]
    assert summary["compared_count"].tolist() == [0, 0, 0]
    assert summary["concordance"].isna().all()
    _check_position_only_thresholds(inputs)


def test_disagreements_at_different_inputs() -> None:
    inputs = [
        _data(("rs1", "1", 10, "AA")),
        _data(("rs1", "1", 11, "GG"), ("rs2", "1", 20, "AA"), ("rs3", "1", 30, "CT")),
        _data(("rs1", "1", 11, "TT"), ("rs2", "1", 20, "GG"), ("rs3", "1", 30, "CT")),
    ]
    _, report = merge(inputs, discrepant_genotypes_threshold=2, return_report=True)
    # Input 2 shares all three IDs. Only rs2 and rs3 can be compared.
    assert list(report.discrepant_positions().itertuples(name=None)) == [
        ("rs1", "1", 10, "AA", "1", 11, "GG", 1),
    ]
    assert list(report.discrepant_genotypes().itertuples(name=None)) == [
        ("rs2", "1", 20, "AA", "1", 20, "GG", 2),
    ]
    summary = report.summary
    assert summary["common_count"].tolist() == [0, 1, 3]
    assert summary["position_discrepancy_count"].tolist() == [0, 1, 0]
    assert summary["genotype_discrepancy_count"].tolist() == [0, 0, 1]
    assert summary["compared_count"].tolist() == [0, 0, 2]
    assert summary["concordance"].iloc[:2].isna().all()
    assert summary["concordance"].iloc[2] == 0.5
    for return_report in (False, True):
        with pytest.raises(MergeError):
            merge(inputs, discrepant_genotypes_threshold=1, return_report=return_report)


@pytest.mark.parametrize("call", [None, "AA"])
def test_different_positions_without_genotype_conflict(call: str | None) -> None:
    inputs = [_data(("rs1", "1", 10, "AA")), _data(("rs1", "1", 11, call))]
    result, report = merge(inputs, discrepant_genotypes_threshold=1, return_report=True)
    # The second position alone excludes rs1, even with no competing call.
    assert result.frame.empty
    assert report.summary["position_discrepancy_count"].tolist() == [0, 1]
    assert report.summary["compared_count"].tolist() == [0, 0]
    assert report.discrepant_genotypes().empty


def test_raw_disagreements_at_two_positions() -> None:
    raw = _data(
        ("rs1", "1", 10, None),
        ("rs1", "1", 10, "AA"),
        ("rs1", "1", 10, "GG"),
        ("rs1", "1", 11, "TT"),
        ("rs1", "1", 11, "CC"),
    )
    result, report = merge(
        [raw],
        discrepant_positions_threshold=2,
        discrepant_genotypes_threshold=2,
        return_report=True,
    )
    assert result.frame.empty
    # The no-call establishes 10. TT is the first observation at 11.
    (pair,) = report.discrepant_positions().itertuples()
    assert (pair.Index, pair.chrom, pair.pos) == ("rs1", "1", 10)
    assert pd.isna(pair.genotype)
    assert (pair.chrom_added, pair.pos_added, pair.genotype_added) == ("1", 11, "TT")
    assert pair.input_index == 0
    assert report.discrepant_genotypes().empty
    assert report.summary["position_discrepancy_count"].tolist() == [1]
    assert report.summary["genotype_discrepancy_count"].tolist() == [0]
    assert report.summary["compared_count"].tolist() == [0]
    assert report.summary["concordance"].isna().all()
    _check_position_only_thresholds([raw])


@pytest.mark.parametrize("earlier_report", [False, True])
@pytest.mark.parametrize("excluded_first", [False, True])
@pytest.mark.parametrize("chrom", [None, "X"])
def test_exclusion_survives_another_merge(
    earlier_report: bool, excluded_first: bool, chrom: str | None
) -> None:
    inputs = [_data(("rs1", "X", 10, "AA")), _data(("rs1", "X", 11, "AA"))]
    if earlier_report:
        excluded, _ = merge(inputs, return_report=True)
    else:
        excluded = merge(inputs)
    assert excluded.frame.empty

    other = _data(("rs1", "1", 10, "AA"), ("rs2", "1", 20, "CT"))
    datasets = [excluded, other] if excluded_first else [other, excluded]
    result, report = merge(datasets, chrom=chrom, return_report=True)
    # Restricting additions to X leaves chromosome 1 only from the first input.
    expected = [] if excluded_first and chrom == "X" else [("rs2", "1", 20, "CT")]
    assert list(result.frame.itertuples(name=None)) == expected
    assert report.summary["common_count"].tolist() == [0, 0]
    assert report.summary["position_discrepancy_count"].tolist() == [0, 0]
    assert report.summary["genotype_discrepancy_count"].tolist() == [0, 0]
    assert report.discrepant_positions().empty
    assert report.discrepant_genotypes().empty
