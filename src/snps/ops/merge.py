"""Merge normalized SNP data by rsID."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import replace
from itertools import islice

import numpy as np
import pandas as pd

from snps.constants import VALID_BUILDS
from snps.data import SNPData, get_empty_snps_dataframe
from snps.exceptions import SNPsError
from snps.ops.remap import remap as remap_data
from snps.resources._protocol import ResourceProvider
from snps.results import MergeReport, _copy_frame_labels


class MergeError(SNPsError):
    """A merge reached a discrepancy threshold."""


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


_ComparisonDetails = tuple[pd.Index, pd.DataFrame, pd.DataFrame]


def _compare(
    current: pd.DataFrame,
    added: pd.DataFrame,
    *,
    discrepant_positions_threshold: int,
    discrepant_genotypes_threshold: int,
    return_report: bool,
) -> tuple[pd.Index, _ComparisonDetails | None]:
    """Compare positions and genotypes for shared rsIDs."""
    common = _join_shared_rsids(current, added)
    position_mask = (
        common["chrom"].astype(object) != common["chrom_added"].astype(object)
    ) | (common["pos"] != common["pos_added"])
    if int(position_mask.sum()) >= discrepant_positions_threshold:
        raise MergeError(
            "Too many SNPs differ in position; ensure SNPs have same build"
        )

    genotype_mask = _genotype_mismatch_mask(common)
    if int(genotype_mask.sum()) >= discrepant_genotypes_threshold:
        raise MergeError(
            "Too many SNPs differ in their genotype; ensure file is for same individual"
        )

    if not return_report:
        return common.index[genotype_mask], None
    conflict_rows = common.loc[genotype_mask]
    return conflict_rows.index, (common.index, common.loc[position_mask], conflict_rows)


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
) -> tuple[SNPData, _ComparisonDetails | None]:
    """Merge two datasets after the caller has handled their builds."""
    existing = current.frame
    added = incoming._frame
    if chrom is not None:
        existing = existing.loc[existing["chrom"] == chrom]
        added = added.loc[added["chrom"] == chrom]

    conflicting_rsids, details = _compare(
        existing,
        added[["chrom", "pos", "genotype"]],
        discrepant_positions_threshold=discrepant_positions_threshold,
        discrepant_genotypes_threshold=discrepant_genotypes_threshold,
        return_report=return_report,
    )
    result = replace(
        current,
        _frame=_combine_frames(current._frame, added, conflicting_rsids),
        source=current.source + incoming.source,
        build_detected=current.build_detected and incoming.build_detected,
    )
    return result.sort(), details


def _collect_discrepancies(tables: list[pd.DataFrame]) -> pd.DataFrame:
    """Combine discrepancy tables in input order."""
    empty = get_empty_snps_dataframe()
    schema = _join_shared_rsids(empty, empty)
    schema["input_index"] = np.int64(0)
    tagged = [
        table.assign(input_index=i)
        for i, table in enumerate(tables, start=1)
        if not table.empty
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
    """Merge datasets in input order on the first dataset's build."""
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
        if not data._frame.index.is_unique or "genotype_conflicted" in data._frame:
            raise ValueError(
                "Merging requires unique rsIDs without flagged genotype conflicts"
            )

    if return_report:
        inputs = [(result.source, result._frame.index[:0], 0, 0)]
        position_tables = []
        genotype_tables = []
    for incoming in islice(datasets, 1, None):
        if incoming.build != result.build:
            mapped = remap_data(incoming, result.build, resources=resources)
            assert isinstance(mapped, SNPData)
            incoming = mapped
        result, details = _merge_pair(
            result,
            incoming,
            discrepant_positions_threshold=discrepant_positions_threshold,
            discrepant_genotypes_threshold=discrepant_genotypes_threshold,
            chrom=chrom,
            return_report=return_report,
        )
        if details is not None:
            common_rsids, position_rows, genotype_rows = details
            position_tables.append(position_rows)
            genotype_tables.append(genotype_rows)
            inputs.append(
                (incoming.source, common_rsids, len(position_rows), len(genotype_rows))
            )

    result = replace(
        result,
        _frame=_copy_frame_labels(result._frame.copy()),
        source=tuple(dict.fromkeys(result.source)),
    )
    if not return_report:
        return result
    return result, MergeReport(
        inputs,
        _collect_discrepancies(position_tables),
        _collect_discrepancies(genotype_tables),
    )
