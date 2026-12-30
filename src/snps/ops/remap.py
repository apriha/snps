"""Remap normalized SNPs between genome builds."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import numpy.typing as npt
import pandas as pd

from snps.constants import BUILD_ASSEMBLY_MAP
from snps.data import SNPData
from snps.resources._protocol import ChromosomeMapping, MappingBlock, ResourceProvider
from snps.resources._provider import default_provider
from snps.results import RemapReport, _copy_frame_labels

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


def _mapping_offsets(
    positions: npt.NDArray[np.int64], blocks: list[MappingBlock]
) -> tuple[npt.NDArray[np.int8], npt.NDArray[np.int64]]:
    """Return each position's direction (zero if unmapped) and signed offset."""
    boundaries = sorted(
        {
            point
            for block in blocks
            for point in (block["original"]["start"], block["original"]["end"] + 1)
        }
    )
    first_bin = {point: i for i, point in enumerate(boundaries, start=1)}
    bins = np.searchsorted(boundaries, positions, side="right")
    unplaced = np.zeros(len(boundaries) + 1, dtype=bool)
    unplaced[bins] = True
    directions = np.zeros(len(unplaced), dtype=np.int8)
    offsets = np.zeros(len(unplaced), dtype=np.int64)

    for block in blocks:
        original, mapped = block["original"], block["mapped"]
        start, end = original["start"], original["end"]
        mapped_start, mapped_end = mapped["start"], mapped["end"]
        if (
            original["seq_region_name"] != mapped["seq_region_name"]
            or end - start != mapped_end - mapped_start
        ):
            continue

        left = first_bin[start]
        eligible = left + np.flatnonzero(unplaced[left : first_bin[end + 1]])
        if not eligible.size:
            continue
        reverse = original["strand"] != mapped["strand"]
        directions[eligible] = -1 if reverse else 1
        offsets[eligible] = mapped_end + start if reverse else mapped_start - start
        unplaced[eligible] = False

    return directions[bins], offsets[bins]


def _remap_chromosome(
    frame: pd.DataFrame, mapping: ChromosomeMapping, *, complement_bases: bool
) -> pd.DataFrame:
    """Return all rows with ``remapped`` indicating which have target coordinates."""
    positions = frame["pos"].to_numpy(dtype=np.int64)
    direction, offset = _mapping_offsets(positions, mapping["mappings"])
    target = direction * positions + offset
    if target.min() < 0 or target.max() > np.iinfo(np.uint32).max:
        raise OverflowError("Mapped position out of bounds for uint32")

    remapped = direction != 0
    frame = frame.copy()
    frame["remapped"] = remapped
    frame["pos"] = np.where(remapped, target, positions).astype(np.uint32)
    reverse = direction < 0
    if complement_bases and reverse.any():
        codes, calls = pd.factorize(
            frame.loc[reverse, "genotype"], use_na_sentinel=False
        )
        complements = np.array(
            [_complement_bases(call) for call in calls], dtype=object
        )
        frame.loc[reverse, "genotype"] = complements[codes]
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
