from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from snps.data import SNPData, get_empty_snps_dataframe
from snps.ops.clean import CleanStepResult, clean
from snps.results import CleanResult
from snps.testing import create_snp_df


def test_clean_returns_sorted_calls_and_original_removed_rows() -> None:
    frame = create_snp_df(
        ["rs1,rs5", "rs3", "rs2", "rs1"],
        ["2", "MT", "MT", "1"],
        [200, 300, 100, 100],
        ["AG", "TC", "TT", "AA"],
    ).assign(phased=[False, True, False, True])
    data = SNPData(frame, build_original=38, source=("synthetic",))
    before = frame.copy()

    result = clean(data)

    pd.testing.assert_frame_equal(data._frame, before)
    assert (data.build, data.build_detected) == (0, False)
    assert (result.data.build, result.data.build_detected) == (37, False)
    assert result.data.build_original == data.build_original == 38
    assert result.data.source == data.source == ("synthetic",)
    assert list(result.data.frame.itertuples(name=None)) == [
        ("rs1", "1", 100, "AA"),
        ("rs2", "MT", 100, "T"),
    ]
    assert list(result.data.phased.items()) == [("rs1", True), ("rs2", False)]
    assert list(result.duplicate.itertuples(name=None)) == [("rs1", "2", 200, "AG")]
    assert list(result.heterozygous_mt.itertuples(name=None)) == [
        ("rs3", "MT", 300, "TC"),
    ]
    expected_empty = get_empty_snps_dataframe()
    expected_empty.index = expected_empty.index.astype("str")
    pd.testing.assert_frame_equal(result.discrepant_xy, expected_empty)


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
            [7500000, 7500001, 7000000, 100],
            ["TT", "AA", "AG", "AG"],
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
def test_report_category_labels_are_detached(container: str, source: str) -> None:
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
