from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from snps.data import SNPData, get_empty_snps_dataframe
from snps.ops.clean import (
    CleanStepResult,
    clean,
    cleaning_steps,
    deduplicate_mt,
    deduplicate_rsids,
    deduplicate_xy,
)
from snps.results import CleanResult
from snps.testing import create_snp_df


def test_clean_returns_sorted_calls_and_original_removed_rows() -> None:
    frame = create_snp_df(
        ["rs3", "rs2", "rs1,rs5", "rs1"],
        ["MT", "MT", "1", "1"],
        [300, 100, 100, 100],
        ["TC", "TT", "AG", "GA"],
    ).assign(phased=[True, False, False, True])
    data = SNPData(frame, build_original=38, source=("synthetic",))
    before = frame.copy()

    result = clean(data)

    pd.testing.assert_frame_equal(data._frame, before)
    assert (data.build, data.build_detected) == (0, False)
    assert (result.data.build, result.data.build_detected) == (37, False)
    assert result.data.build_original == data.build_original == 38
    assert result.data.source == data.source == ("synthetic",)
    assert list(result.data.frame.itertuples(name=None)) == [
        ("rs1", "1", 100, "GA"),
        ("rs2", "MT", 100, "T"),
    ]
    assert list(result.data.phased.items()) == [("rs1", True), ("rs2", False)]
    assert list(result.duplicate.itertuples(name=None)) == [("rs1", "1", 100, "AG")]
    assert list(result.heterozygous_mt.itertuples(name=None)) == [
        ("rs3", "MT", 300, "TC"),
    ]
    expected_empty = get_empty_snps_dataframe()
    expected_empty.index = expected_empty.index.astype("str")
    pd.testing.assert_frame_equal(result.discrepant_xy, expected_empty)


def test_clean_extends_categories_only_for_shortened_calls() -> None:
    frame = create_snp_df(
        ["rs1", "rs2", "rs3", "rs4"],
        ["1", "MT", "MT", "MT"],
        [10, 100, 200, 300],
        ["CC", "TT", "AA", "GG"],
    )
    categories = ["TT", "CC", "GG", "AA"]
    frame["genotype"] = pd.Categorical(
        frame["genotype"], categories=categories, ordered=True
    )
    frame.at["rs4", "genotype"] = None

    calls = clean(SNPData(frame)).data.frame["genotype"]

    assert calls.iloc[:3].tolist() == ["CC", "T", "A"]
    assert pd.isna(calls.at["rs4"])
    assert calls.cat.categories.tolist() == [*categories, "T", "A"]
    assert calls.cat.ordered


@pytest.mark.parametrize("genotype", ["TT", "T"])
def test_allele_cleanup_copies_positions_and_rsids(genotype: str) -> None:
    frame = create_snp_df(["rs1", "rs2"], ["1", "MT"], [1, 100], ["AT", genotype])
    frame.index = frame.index.astype("str")
    data = SNPData(frame, build=37, build_detected=True)
    cleaned = deduplicate_mt(data, None).data.frame

    positions = cleaned["pos"].to_numpy(copy=False)
    positions.setflags(write=True)
    positions[0] = 123
    rsids = cleaned.index.to_numpy(copy=False)
    rsids.setflags(write=True)
    rsids[0] = "other"

    assert data.frame["pos"].tolist() == [1, 100]
    assert data.frame.index.tolist() == ["rs1", "rs2"]


def test_cleanup_of_interleaved_xy_calls_with_one_rsid() -> None:
    frame = (
        create_snp_df(
            ["rs1"] * 4,
            ["Y", "X", "Y", "X"],
            [7_500_000, 7_500_001, 7_500_002, 7_500_003],
            ["GG", "CG", "AG", "TT"],
        )
        .astype({"genotype": "category"})
        .assign(phased=True)
    )

    result = deduplicate_xy(SNPData(frame, build=37), None)

    assert list(result.data.frame.itertuples(name=None)) == [
        ("rs1", "Y", 7_500_000, "G"),
        ("rs1", "X", 7_500_003, "T"),
    ]
    assert not result.data.phased.any()
    assert result.data.frame["genotype"].cat.categories[-2:].tolist() == ["T", "G"]
    assert list(result.reports["discrepant_xy"].itertuples(name=None)) == [
        ("rs1", "X", 7_500_001, "CG"),
        ("rs1", "Y", 7_500_002, "AG"),
    ]


@pytest.mark.parametrize(("chrom", "pos"), [("X", 7_500_000), ("MT", 100)])
def test_legacy_cleanup_shortens_by_rsid_and_keeps_phase(chrom: str, pos: int) -> None:
    frame = create_snp_df(
        ["rs1", "rs1"], ["1", chrom], [123, pos], ["AG", "TT"]
    ).assign(phased=True)
    steps = cleaning_steps(deduplicate=False, _legacy_duplicates=True)

    result = clean(SNPData(frame), steps=steps)

    assert result.data.frame["genotype"].tolist() == ["A", "T"]
    assert result.data.phased.all()


def test_interleaved_duplicates_keep_group_order_and_matching_phase_sets() -> None:
    frame = create_snp_df(
        ["rs3", "rs1", "rs4", "rs2", "rs3", "rs2", "rs1"],
        ["1"] * 7,
        [30, 10, 40, 20, 30, 20, 10],
        ["AG", "GA", "TT", "TC", "AG", "CT", "TT"],
    ).assign(
        phased=[False, True, True, True, True, True, False],
        phase_set=pd.array([None, 1, 2, 3, 4, 5, None], dtype="Int64"),
    )
    frame.index = frame.index.astype("str")
    data = SNPData(frame)
    result = deduplicate_rsids(data, None)

    expected = frame.iloc[[4, 1, 2, 5]].copy()
    expected.loc["rs1", "genotype"] = None
    expected.loc[["rs1", "rs2"], "phased"] = False
    expected.loc[["rs1", "rs2"], "phase_set"] = pd.NA
    expected["genotype_conflicted"] = [False, True, False, False]
    pd.testing.assert_frame_equal(result.data._frame, expected)
    pd.testing.assert_frame_equal(
        result.reports["duplicate"], data.frame.iloc[[0, 1, 3, 6]]
    )


@pytest.mark.parametrize(
    ("calls", "expected"),
    [
        (["ID", "DI"], "DI"),
        (["A", "AA"], None),
        (["AN", "NA"], None),
        (["ACT", "TCA"], None),
        (["ACT", "ACT"], "ACT"),
    ],
)
def test_allele_counts_and_opaque_calls(calls: list[str], expected: str | None) -> None:
    frame = create_snp_df(["rs1"] * 2, ["1"] * 2, [10] * 2, calls)
    result = deduplicate_rsids(SNPData(frame.astype({"genotype": "string"})), None)

    assert result.data._genotype_conflicted.tolist() == [expected is None]
    pd.testing.assert_series_equal(
        result.data.frame["genotype"],
        pd.Series([expected], index=frame.index[:1], name="genotype", dtype="string"),
    )


def test_missing_call_still_has_coordinates() -> None:
    frame = create_snp_df(["rs2", "rs2"], ["1", "1"], [10, 11], ["AG", "AG"])
    frame.index = frame.index.astype("str")
    frame.loc[frame["pos"] == 11, "genotype"] = None
    data = SNPData(frame)

    with pytest.raises(ValueError, match="rs2"):
        clean(data)
    skipped = clean(data, steps=cleaning_steps(deduplicate=False))
    pd.testing.assert_frame_equal(skipped.data.frame, frame)


@pytest.mark.parametrize("categorical", [False, True])
def test_duplicate_report_keeps_input_order_and_dtypes_before_sorting(
    categorical: bool,
) -> None:
    dtype = pd.CategoricalDtype(ordered=True) if categorical else "string"
    frame = create_snp_df(
        ["rs2", "rs1", "rs2", "rs1"],
        ["2", "1", "2", "1"],
        [20, 10, 20, 10],
        ["GA", "CC", "TT", "GG"],
    ).astype({"chrom": dtype, "genotype": dtype})
    frame.index = frame.index.astype("str")

    result = clean(SNPData(frame))
    pd.testing.assert_frame_equal(result.duplicate, frame)
    assert result.data.frame.index.tolist() == ["rs1", "rs2"]
    assert result.data._genotype_conflicted.tolist() == [True, True]

    empty = result.duplicate.iloc[:0]
    for steps in ((), cleaning_steps(deduplicate=False)):
        skipped = clean(SNPData(frame), steps=steps)
        pd.testing.assert_frame_equal(skipped.duplicate, empty)

    for source in (empty, frame.iloc[:2]):
        result = clean(SNPData(source))
        pd.testing.assert_frame_equal(result.duplicate, empty)
        assert "genotype_conflicted" not in result.data._frame
        assert result.data._genotype_conflicted.tolist() == [False] * len(source)


@pytest.mark.parametrize("categorical", [False, True])
def test_conflict_flags_are_copied_and_dropped_after_filtering(
    categorical: bool,
) -> None:
    frame = create_snp_df(["rs1", "rs2"], ["1", "1"], [10, 11], ["AG", "TT"])
    frame.at["rs1", "genotype"] = None
    if categorical:
        frame.index = pd.CategoricalIndex(frame.index)
    flags = np.array([True, False])
    frame["genotype_conflicted"] = pd.Series(flags, index=frame.index, copy=False)
    data = SNPData(frame)
    flags[0] = False
    assert not frame["genotype_conflicted"].iloc[0]
    assert data._genotype_conflicted.tolist() == [True, False]

    filtered = data.with_frame(data._frame.iloc[1:])
    assert "genotype_conflicted" not in filtered._frame
    for source, expected, ids in (
        (data, [True, False], ["rs1", "rs2"]),
        (filtered, [False], ["rs2"]),
    ):
        mask = source._genotype_conflicted
        mask.array[0] = not expected[0]
        values = source._genotype_conflicted.to_numpy(copy=False)
        values.setflags(write=True)
        values[-1] = True
        index = mask.index
        labels = index.categories if isinstance(index, pd.CategoricalIndex) else index
        names = labels.to_numpy(copy=False)
        names.setflags(write=True)
        names[0] = "other"

        assert source._genotype_conflicted.tolist() == expected
        original = source.frame.index
        assert original.tolist() == ids
        if isinstance(original, pd.CategoricalIndex):
            assert original.categories.tolist() == ["rs1", "rs2"]


def test_reports_own_input_buffers_and_isolate_views() -> None:
    data = SNPData()
    report = create_snp_df(["rs1"], ["1"], [100], ["AG"])
    positions = np.array([100], dtype=np.uint32)
    report["pos"] = pd.Series(positions, index=report.index, copy=False)
    reports = {"duplicate": report, "discrepant_xy": report, "heterozygous_mt": report}
    step_result = CleanStepResult(data, reports)
    result = CleanResult(data, report, report, report)

    reports.clear()
    positions[0] = 200
    assert report.at["rs1", "pos"] == 200
    report.at["rs1", "genotype"] = "AA"

    with pytest.raises(TypeError):
        step_result.reports["duplicate"] = report

    for frame in (step_result.reports["duplicate"], result.duplicate):
        frame.at["rs1", "genotype"] = "CC"

    expected = [("rs1", "1", 100, "AG")]
    for frame in (
        *step_result.reports.values(),
        result.duplicate,
        result.discrepant_xy,
        result.heterozygous_mt,
    ):
        assert list(frame.itertuples(name=None)) == expected


@pytest.mark.parametrize("container", ["step", "result"])
@pytest.mark.parametrize("name", ["duplicate", "discrepant_xy", "heterozygous_mt"])
@pytest.mark.parametrize(("column", "value"), [("pos", 456), ("genotype", "CC")])
def test_report_array_assignment_is_isolated(
    container: str, name: str, column: str, value: int | str
) -> None:
    data = SNPData()
    report = create_snp_df(["rs1"], ["1"], [100], ["AG"])
    if container == "step":
        step_result = CleanStepResult(data, {name: report})

        def read_report() -> pd.DataFrame:
            return step_result.reports[name]
    else:
        result = CleanResult(data, report, report, report)

        def read_report() -> pd.DataFrame:
            return getattr(result, name)

    read_report()[column].array[0] = value

    assert list(read_report().itertuples(name=None)) == [("rs1", "1", 100, "AG")]


def test_empty_clean_reports_match_populated_report_schema() -> None:
    data = SNPData(
        create_snp_df(
            ["rs1", "rs1", "rs2", "rs3"],
            ["X", "X", "Y", "MT"],
            [7500000, 7500000, 7000000, 100],
            ["TT", "TT", "AG", "AG"],
        )
    )
    populated = clean(data)
    no_removals = SNPData(create_snp_df(["rs1"], ["X"], [7500000], ["TT"]))

    for result in (clean(SNPData()), clean(data, steps=()), clean(no_removals)):
        for name in ("duplicate", "discrepant_xy", "heterozygous_mt"):
            expected = getattr(populated, name)
            assert len(expected) == 1
            pd.testing.assert_frame_equal(
                getattr(result, name), expected.iloc[:0], check_index_type=True
            )


@pytest.mark.parametrize("container", ["step", "result"])
@pytest.mark.parametrize("source", ["input", "getter"])
def test_report_category_labels_are_independent(container: str, source: str) -> None:
    def categorical_report() -> pd.DataFrame:
        frame = create_snp_df(
            ["rs1", "rs2"], ["X", "X"], [7500000, 7500001], ["AG", "AG"]
        )
        frame["chrom"] = pd.Categorical(
            frame["chrom"], categories=pd.Index(["X", "MT"], dtype=object), ordered=True
        )
        frame["genotype"] = pd.Categorical.from_codes(
            [0, -1], categories=pd.Index(["AG", "AA"], dtype=object)
        )
        frame.columns = pd.CategoricalIndex(
            frame.columns,
            categories=pd.Index(["chrom", "pos", "genotype", "unused"], dtype=object),
            ordered=True,
            name="fields",
        )
        frame.index = frame.index.astype("str")
        return frame

    report = categorical_report()
    step_result = CleanStepResult(SNPData(), {"duplicate": report})
    result = CleanResult(SNPData(), report, report, report)

    def read_report() -> pd.DataFrame:
        return (
            step_result.reports["duplicate"]
            if container == "step"
            else result.duplicate
        )

    target = report if source == "input" else read_report()
    for column, replacement in (("chrom", "Y"), ("genotype", "TT")):
        categories = target[column].cat.categories.to_numpy(copy=False)
        categories.setflags(write=True)
        categories[0] = replacement
        assert target.at["rs1", column] == replacement

    labels = target.columns.categories.to_numpy(copy=False)
    labels.setflags(write=True)
    labels[0] = "bad"
    assert target.columns[0] == "bad"

    expected = categorical_report()
    pd.testing.assert_frame_equal(read_report(), expected)
    if source == "getter":
        pd.testing.assert_frame_equal(report, expected)
