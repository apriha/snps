"""Remap normalized SNPs between genome builds."""

from __future__ import annotations

import logging
from dataclasses import replace

import numpy as np
import pandas as pd

from snps.constants import BUILD_ASSEMBLY_MAP
from snps.data import SNPData
from snps.resources._protocol import ChromosomeMapping, ResourceProvider
from snps.resources._provider import default_provider
from snps.results import RemapReport, _copy_frame_labels

logger = logging.getLogger(__name__)
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _complement_bases(genotype: str) -> str | float:
    return np.nan if pd.isna(genotype) else genotype.translate(_COMPLEMENT)


def _source_rows(data: SNPData, *, complement_bases: bool) -> pd.DataFrame:
    """Keep rows distinct even when they share an rsID."""
    frame = data._frame.reset_index(drop=True)
    genotypes = frame["genotype"]
    if complement_bases and isinstance(genotypes.dtype, pd.CategoricalDtype):
        # All chromosomes need the same categories when combined.
        categories = genotypes.cat.categories
        complements = categories.map(_complement_bases)
        frame["genotype"] = genotypes.cat.add_categories(
            complements.difference(categories, sort=False)
        )
    return frame


def _remap_chromosome(
    frame: pd.DataFrame, mapping: ChromosomeMapping, *, complement_bases: bool
) -> pd.DataFrame:
    """Return all rows with ``remapped`` indicating which have target coordinates."""
    frame = frame.copy()
    frame["remapped"] = False
    pos_start = int(frame["pos"].min())
    pos_end = int(frame["pos"].max())

    for block in mapping["mappings"]:
        original, mapped = block["original"], block["mapped"]
        start, end = original["start"], original["end"]
        mapped_start, mapped_end = mapped["start"], mapped["end"]
        region = original["seq_region_name"]
        mapped_region = mapped["seq_region_name"]
        if end < pos_start or start > pos_end:
            continue
        rows = frame.index[~frame["remapped"] & frame["pos"].between(start, end)]
        if rows.empty:
            continue
        if region != mapped_region:
            logger.warning(
                f"discrepant chroms for {len(rows)} SNPs from {region} to {mapped_region}"
            )
            continue
        if end - start != mapped_end - mapped_start:
            logger.warning(
                f"discrepant coords for {len(rows)} SNPs from {region}:{start}-{end} "
                f"to {mapped_region}:{mapped_start}-{mapped_end}"
            )
            continue

        if original["strand"] != mapped["strand"]:
            frame.loc[rows, "pos"] = mapped_end - (frame.loc[rows, "pos"] - start)
            if complement_bases:
                frame.loc[rows, "genotype"] = [
                    _complement_bases(call) for call in frame.loc[rows, "genotype"]
                ]
        else:
            # Adding a negative offset to uint32 positions raises OverflowError.
            offset = mapped_start - start
            frame.loc[rows, "pos"] = (
                frame["pos"] - abs(offset) if offset < 0 else frame["pos"] + offset
            )
        frame.loc[rows, "remapped"] = True
    return frame


def remap(
    data: SNPData,
    target: int,
    *,
    complement_bases: bool = True,
    resources: ResourceProvider | None = None,
    return_report: bool = False,
) -> SNPData | tuple[SNPData, RemapReport]:
    """Return a new ``SNPData`` containing only SNPs mapped to the target build.

    The optional report lists unmapped SNPs at their original coordinates.
    """
    for build in (data.build, target):
        if not isinstance(build, int) or build not in BUILD_ASSEMBLY_MAP:
            raise ValueError("Remapping requires build 36, 37 or 38")

    unplaced = None
    if data.build == target or not data.valid:
        placed = data._frame.copy()
    else:
        if resources is None:
            resources = default_provider()
        mappings = resources.get_assembly_mapping_data(
            BUILD_ASSEMBLY_MAP[data.build], BUILD_ASSEMBLY_MAP[target]
        )
        frame = _source_rows(data, complement_bases=complement_bases)
        chunks = []
        for chrom in data.chromosomes:
            if chrom not in mappings:
                continue
            mapped = _remap_chromosome(
                frame.loc[frame["chrom"] == chrom],
                mappings[chrom],
                complement_bases=complement_bases,
            )
            mask = mapped.pop("remapped")
            if mask.any():
                chunks.append(mapped.loc[mask])
        if return_report:
            unplaced = np.ones(len(frame), dtype=bool)
        if chunks:
            placed = pd.concat(chunks)
            if unplaced is not None:
                unplaced[placed.index] = False
            placed.index = data._frame.index[placed.index]
        else:
            placed = data._frame.iloc[:0].copy()

    result = replace(data, _frame=_copy_frame_labels(placed), build=target)
    if data.build != target and result.valid:
        result = result.sort()
    if not return_report:
        return result
    unmapped = data.frame.iloc[:0] if unplaced is None else data.frame.loc[unplaced]
    return result, RemapReport(unmapped)
