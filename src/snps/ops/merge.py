"""Merge normalized SNP data by rsID."""

from __future__ import annotations

import re
from collections.abc import Sequence
from dataclasses import dataclass, replace

import numpy as np
import numpy.typing as npt
import pandas as pd

from snps.constants import VALID_BUILDS
from snps.data import SNPData, get_empty_snps_dataframe
from snps.exceptions import SNPsError
from snps.ops.clean import _deduplicate_rsids, _resolve_calls, rename_rsids
from snps.ops.remap import remap as remap_data
from snps.resources._protocol import ResourceProvider
from snps.results import MergeReport, _copy_frame_labels, _InputSummary


class MergeError(SNPsError):
    """A merge reached a discrepancy threshold."""


def _check_positions(count: int, limit: int) -> None:
    if count >= limit:
        raise MergeError(
            "Too many SNPs differ in position; ensure SNPs have same build"
        )


def _check_genotypes(count: int, limit: int) -> None:
    if count >= limit:
        raise MergeError(
            "Too many SNPs differ in their genotype; ensure file is for same individual"
        )


def _ploidy(calls: pd.Series[str]) -> npt.NDArray[np.int8]:
    codes, tokens = pd.factorize(calls)
    lengths = [len(gt) if re.fullmatch("[ACGTID]{1,2}", gt) else 0 for gt in tokens]
    return np.array([*lengths, 0], dtype=np.int8)[codes]


def _different_positions(common: pd.DataFrame) -> pd.Series[bool]:
    return (common["chrom"].astype(object) != common["chrom_added"].astype(object)) | (
        common["pos"] != common["pos_added"]
    )


def _join_shared_rsids(current: pd.DataFrame, added: pd.DataFrame) -> pd.DataFrame:
    return current.merge(
        added, how="inner", left_index=True, right_index=True, suffixes=("", "_added")
    )


def _genotype_mismatch_mask(common: pd.DataFrame) -> pd.Series[bool]:
    """Return True for conflicting calls, ignoring the order of two alleles."""
    first = common["genotype"].astype(object)
    second = common["genotype_added"].astype(object)
    different = first.notna() & second.notna() & (first != second)
    first, second = first[different], second[different]
    length = first.str.len()
    different.loc[different] = (
        (length != second.str.len())
        | (length == 1)
        | ((length == 2) & (first != second.str[::-1]))
    )
    return different


def _combine_frames(
    current: pd.DataFrame, added: pd.DataFrame, conflicting_rsids: pd.Index
) -> pd.DataFrame:
    """Keep phase for shared calls only when both are phased.

    A no-call takes the phase of the genotype that fills it.
    """
    # combine_first drops labels outside an empty incoming frame's categories.
    if added.empty and any(
        isinstance(dtype, pd.CategoricalDtype) for dtype in added.dtypes
    ):
        return current

    unphased = added.index[~added["phased"] & added["genotype"].notna()]
    phase = (current["phased"] & ~current.index.isin(unphased)).where(
        current["genotype"].notna()
    )
    combined = current.assign(phased=phase).combine_first(added)
    combined["pos"] = combined["pos"].astype(np.uint32)
    combined.loc[conflicting_rsids, "genotype"] = np.nan
    combined["phased"] = (
        combined["phased"].fillna(False).astype(bool) & combined["genotype"].notna()
    )
    return combined


def _merge_pair(
    current: SNPData,
    incoming: SNPData,
    *,
    discrepant_positions_threshold: int,
    discrepant_genotypes_threshold: int,
    chrom: str | None,
    return_report: bool,
) -> tuple[SNPData, tuple[pd.Index, pd.DataFrame, pd.DataFrame] | None]:
    """Merge two datasets after the caller has handled their builds."""
    existing = current.frame
    added = incoming._frame
    if chrom is not None:
        existing = existing.loc[existing["chrom"] == chrom]
        added = added.loc[added["chrom"] == chrom]

    common = _join_shared_rsids(existing, added[["chrom", "pos", "genotype"]])
    positions = _different_positions(common)
    _check_positions(int(positions.sum()), discrepant_positions_threshold)
    conflicts = _genotype_mismatch_mask(common)
    _check_genotypes(int(conflicts.sum()), discrepant_genotypes_threshold)
    details = (
        (common.index, common.loc[positions], common.loc[conflicts])
        if return_report
        else None
    )
    conflicting_rsids = common.index[conflicts]
    result = replace(
        current,
        _frame=_combine_frames(current._frame, added, conflicting_rsids),
        source=current.source + incoming.source,
        build_detected=current.build_detected and incoming.build_detected,
    )
    return result.sort(), details


def _pair_rows(first: pd.DataFrame, added: pd.DataFrame) -> pd.DataFrame:
    columns = ["chrom", "pos", "genotype"]
    return pd.concat([first[columns], added[columns].add_suffix("_added")], axis=1)


def _place(
    data: SNPData, target: int, chrom: str | None, resources: ResourceProvider | None
) -> pd.DataFrame:
    """Place rows on the target build and select the requested chromosome."""
    if any("," in rsid for rsid in data._frame.index):
        data = rename_rsids(data, resources).data
    frame = data._frame
    if data.build != target:
        # Remapping can reorder or remove rows. Keep the original row numbers
        # so duplicate genotypes can be reported as they appeared in the input.
        if not frame.index.is_unique:
            data = data.with_frame(frame.assign(source_row=np.arange(len(frame))))
        mapped = remap_data(data, target, resources=resources)
        assert isinstance(mapped, SNPData)
        frame = mapped._frame
        if not frame.index.is_unique:
            frame = frame.sort_values("source_row")
    return frame if chrom is None else frame.loc[frame["chrom"] == chrom]


def _exclude_disputed_positions(
    frames: list[pd.DataFrame],
    excluded: set[str],
    chrom: str | None,
    limit: int,
    report: bool,
) -> list[pd.DataFrame | None]:
    """Find the first location disagreement per rsID before comparing any calls."""
    tables: list[pd.DataFrame | None] = []
    columns = ["chrom", "pos", "genotype"] if report else ["chrom", "pos"]
    firsts = frames[0].iloc[:0][columns]
    for i, frame in enumerate(frames):
        # Include new IDs if they can recur in this input or a later one.
        if not frame.index.is_unique or i + 1 < len(frames):
            first = frame[columns]
            if not first.index.is_unique:
                first = first.loc[~first.index.duplicated()]
            if firsts.empty:
                firsts = first
            elif not first.index.equals(firsts.index):
                new = first.loc[~first.index.isin(firsts.index)]
                if not new.empty:
                    firsts = pd.concat([firsts, new])
        pairs = None
        if not firsts.empty and (i or not frame.index.is_unique):
            previous = firsts.index.get_indexer(frame.index)
            different = np.zeros(len(frame), dtype=bool)
            for col in ("chrom", "pos"):
                different |= firsts[col].to_numpy()[previous] != frame[col].to_numpy()
            rows = np.flatnonzero((previous >= 0) & different)
            ids = frame.index[rows]
            rows = rows[~ids.duplicated() & ~ids.isin(excluded)]
            _check_positions(len(rows), limit)
            excluded.update(frame.index[rows])
            if report and len(rows):
                pairs = _pair_rows(firsts.iloc[previous[rows]], frame.iloc[rows])
        if report:
            tables.append(pairs)
        # Only the first input retains rows outside the chromosome selection.
        if i == 0 and chrom is not None:
            firsts = firsts.loc[firsts["chrom"] == chrom]
    return tables


@dataclass(slots=True)
class _Comparison:
    """Counts and optional details for a single input."""

    common: pd.Index
    report: bool
    conflicts: int = 0
    pairs: pd.DataFrame | None = None
    compared: int = 0
    concordance: float | None = None


def _deduplicate(
    data: SNPData, frame: pd.DataFrame, comparison: _Comparison
) -> pd.DataFrame:
    """Resolve duplicate calls at the same location."""
    source_rows = None
    if "source_row" in frame:
        source_rows = frame["source_row"].to_numpy()
        frame = frame.drop(columns="source_row")
    if frame.index.is_unique:
        return frame

    resolved = _deduplicate_rsids(data.with_frame(frame))[0]._frame
    if "genotype_conflicted" not in resolved:
        return resolved
    flagged = resolved.index[resolved["genotype_conflicted"]]
    if not comparison.report and "genotype_conflicted" not in frame:
        comparison.conflicts = len(flagged)
        return resolved

    # Inherited flags suppress calls but don't constitute a fresh disagreement.
    called = np.flatnonzero(
        frame.index.isin(flagged) & frame["genotype"].notna().to_numpy()
    )
    first = (
        pd.Series(called)
        .groupby(frame.index[called], sort=False, observed=True)
        .transform("first")
        .to_numpy()
    )
    _, different = _resolve_calls(
        frame["genotype"].iloc[first], frame["genotype"].iloc[called], inherited=None
    )
    first, called = first[different], called[different]
    comparison.conflicts = frame.index[called].nunique()
    if comparison.report and len(called):
        original = frame
        ids = frame.index[called]
        if source_rows is not None:
            original = data._frame
            first, called = source_rows[first], source_rows[called]
        comparison.pairs = _pair_rows(
            original.iloc[first].set_axis(ids), original.iloc[called].set_axis(ids)
        )
    return resolved


def _select_calls(
    current: pd.DataFrame, added: pd.DataFrame, fill: pd.Index
) -> pd.DataFrame:
    """Take incoming rows for new sites and filled no-calls."""
    if current.empty:
        return added
    if added.empty:
        return current
    order = current.index.union(added.index, sort=False)
    if len(order) == len(current) and fill.empty:
        return current.copy(deep=False)
    rows = current.index.get_indexer(order)
    if not fill.empty:
        rows[order.get_indexer(fill)] = -1
    take = np.flatnonzero(rows < 0)
    incoming = added.loc[order[take]]
    rows[take] = np.arange(len(current), len(current) + len(incoming))
    # All incoming rsIDs already exist, so keep their current coordinates.
    if len(order) == len(current):
        fixed = ["chrom", "pos"]
        calls = pd.concat(
            [current.drop(columns=fixed), incoming.drop(columns=fixed)],
            ignore_index=True,
        )
        return pd.concat([current[fixed], calls.take(rows).set_axis(order)], axis=1)
    return pd.concat([current, incoming], ignore_index=True).take(rows).set_axis(order)


def _merge_calls(
    current: pd.DataFrame,
    added: pd.DataFrame,
    excluded: set[str],
    comparison: _Comparison,
) -> pd.DataFrame:
    """Compare only markers with a single location across all inputs."""
    common = _join_shared_rsids(current[["genotype"]], added[["genotype"]])
    if comparison.report:
        comparison.common = common.index
    if excluded:
        common = common.loc[~common.index.isin(excluded)]
    keys = common.index
    left, right = common["genotype"], common["genotype_added"]
    inherited = np.zeros(len(keys), dtype=bool)
    for frame in (current, added):
        if "genotype_conflicted" in frame:
            inherited |= frame["genotype_conflicted"].reindex(keys).to_numpy()
    fill, suppress = _resolve_calls(left, right, inherited=inherited)
    fresh = keys[suppress & ~inherited]
    # A within-input conflict already suppressed its call.
    comparison.conflicts += len(fresh)
    if comparison.report:
        if len(fresh):
            pairs = _pair_rows(current.loc[fresh], added.loc[fresh])
            comparison.pairs = pd.concat([comparison.pairs, pairs])
        copies = _ploidy(left)
        comparable = (copies != 0) & (copies == _ploidy(right))
        comparison.compared = int(comparable.sum())
        if comparison.compared:
            comparison.concordance = float((~suppress[comparable]).mean())

    fill_ids = keys[fill]
    suppressed = keys[suppress]
    clear = suppressed
    if current["phased"].any():
        unphased = right.notna() & ~added["phased"].reindex(keys)
        clear = keys[unphased.to_numpy() | suppress]
    del common, keys, left, right
    result = _select_calls(current, added, fill_ids)
    if len(suppressed):
        if "genotype_conflicted" not in result:
            result["genotype_conflicted"] = False
        result.loc[suppressed, "genotype_conflicted"] = True
        result.loc[suppressed, "genotype"] = np.nan
    if len(clear):
        result.loc[clear, "phased"] = False
        if "phase_set" in result:
            result.loc[clear, "phase_set"] = pd.NA
    return result


def _restore_unselected(result: SNPData, unselected: pd.DataFrame) -> SNPData:
    """Restore rows from chromosomes excluded by the merge filter.

    An incoming SNP cannot replace an existing SNP on an unselected
    chromosome, even if they share an rsID.
    """
    selected = result._frame.loc[~result._frame.index.isin(unselected.index)]
    combined = pd.concat([unselected, selected])
    # concat infers a string index even when both inputs have object indexes.
    if unselected.index.dtype == object:
        combined.index = combined.index.astype(object)
    return result.with_frame(combined).sort()


def _collect_discrepancies(tables: list[pd.DataFrame | None]) -> pd.DataFrame:
    """Combine discrepancy tables in input order."""
    empty = get_empty_snps_dataframe()
    schema = _join_shared_rsids(empty, empty)
    schema["input_index"] = np.int64(0)
    tagged = [
        table.assign(input_index=i)
        for i, table in enumerate(tables)
        if table is not None and not table.empty
    ]
    return pd.concat(tagged).astype(schema.dtypes) if tagged else schema


def merge(
    datasets: Sequence[SNPData],
    *,
    discrepant_positions_threshold: int = 100,
    discrepant_genotypes_threshold: int = 500,
    remap: bool = True,
    chrom: str | None = None,
    resources: ResourceProvider | None = None,
    return_report: bool = False,
) -> SNPData | tuple[SNPData, MergeReport]:
    """Merge datasets in input order on the first dataset's build.

    When an rsID field contains multiple comma-separated IDs, use the first
    for matching. Exclude rsIDs with conflicting locations before comparing
    genotypes. Conflicting calls at a single location stay missing in later merges.

    Concordance includes only recognized genotype calls of equal ploidy
    at the same location.
    """
    if not datasets:
        raise ValueError("Merging requires at least one dataset")
    for threshold in (discrepant_positions_threshold, discrepant_genotypes_threshold):
        if (
            isinstance(threshold, bool)
            or not isinstance(threshold, int)
            or threshold < 1
        ):
            raise ValueError("Discrepancy thresholds must be positive integers")
    result = datasets[0]
    for data in datasets:
        if not isinstance(data.build, int) or data.build not in VALID_BUILDS:
            raise ValueError("Merging requires build 36, 37 or 38")
        if not remap and data.build != result.build:
            raise ValueError("Merging different builds requires remapping")

    excluded = {rsid for data in datasets for rsid in data._unresolved_rsids}
    frames = [
        _place(data, result.build, chrom if i else None, resources)
        for i, data in enumerate(datasets)
    ]
    positions = _exclude_disputed_positions(
        frames, excluded, chrom, discrepant_positions_threshold, return_report
    )

    inputs: list[_InputSummary] = []
    genotypes: list[pd.DataFrame | None] = []
    unselected = None
    for i, (data, frame) in enumerate(zip(datasets, frames, strict=True)):
        # Keep one row per excluded rsID so it counts once in the overlap.
        if excluded and not frame.index.is_unique:
            if i == 0 and chrom is not None:
                frame = frame.loc[
                    (frame["chrom"] == chrom) | ~frame.index.isin(excluded)
                ]
            frame = frame.loc[~(frame.index.duplicated() & frame.index.isin(excluded))]
        comparison = _Comparison(frame.index[:0], return_report)
        added = _deduplicate(data, frame, comparison)
        if i:
            added = _merge_calls(result._frame, added, excluded, comparison)
        elif chrom is not None and len(datasets) > 1:
            selected = added["chrom"] == chrom
            unselected = added.loc[~selected]
            added = added.loc[selected]
        result = result.with_frame(added)
        del added
        if i or len(datasets) == 1:
            result = result.sort()
        _check_genotypes(comparison.conflicts, discrepant_genotypes_threshold)
        if return_report:
            genotypes.append(comparison.pairs)
            disputed = positions[i]
            inputs.append(
                (
                    data.source,
                    comparison.common,
                    comparison.compared,
                    comparison.concordance,
                    0 if disputed is None else len(disputed),
                    comparison.conflicts,
                )
            )

    if unselected is not None and not unselected.empty:
        result = _restore_unselected(result, unselected)
    frame = result._frame
    if excluded and (drop := frame.index.isin(excluded)).any():
        owned = frame.take(np.flatnonzero(~drop))
    else:
        owned = frame.copy()
    result = replace(
        result,
        _frame=_copy_frame_labels(owned),
        _unresolved_rsids=frozenset(excluded),
        source=tuple(
            dict.fromkeys(label for data in datasets for label in data.source)
        ),
        build_detected=all(data.build_detected for data in datasets),
    )
    if not return_report:
        return result
    return result, MergeReport(
        inputs,
        _collect_discrepancies(positions),
        _collect_discrepancies(genotypes),
    )
