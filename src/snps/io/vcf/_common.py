"""Mechanics shared by the VCF reader and writer.

References
----------
1. The Variant Call Format Version 4.3 specification,
   https://samtools.github.io/hts-specs/VCFv4.3.pdf
"""

from __future__ import annotations

import re
from typing import TYPE_CHECKING

import numpy as np
import numpy.typing as npt
import pandas as pd

from snps.build_constants import CHROM_SIZES
from snps.exceptions import ParseError

if TYPE_CHECKING:
    from snps.resources import ReferenceSequence

VCF_COLUMNS = ("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT")
PHASED = "|"
UNPHASED = "/"
SYMBOLIC_ALLELES = {"I": "<INS>", "D": "<DEL>"}
_NORMALIZED_ALLELES = {allele: base for base, allele in SYMBOLIC_ALLELES.items()}
_BUILD_ALIASES = {
    **{
        alias: build
        for build in CHROM_SIZES
        for alias in (str(build), f"b{build}", f"build {build}")
    },
    "ncbi36": 36,
    "hg18": 36,
    "grch37": 37,
    "hg19": 37,
    "grch38": 38,
    "hg38": 38,
}
_ALLELE_INDEX = re.compile(r"[0-9]+")


def normalize_contig(contig: str) -> str:
    """Remove a single chromosome prefix."""
    return contig.removeprefix("chr")


def canonical_build(value: str) -> int | None:
    """Return the build for an exact alias, or None."""
    return _BUILD_ALIASES.get(
        value.strip().removeprefix('"').removesuffix('"').casefold()
    )


def contig_builds(contig: str, length: str) -> set[int]:
    """Return the builds that declare this chromosome length."""
    if not length.isascii() or not length.isdecimal():
        return set()
    try:
        size = int(length.lstrip("0") or "0")
    except ValueError:
        return set()

    chrom = normalize_contig(contig)
    if chrom == "M":
        chrom = "MT"
    builds = {build for build, sizes in CHROM_SIZES.items() if sizes.get(chrom) == size}
    # hg19 uses legacy chrM and also distributes the rCRS used by GRCh37 and GRCh38.
    # https://hgdownload.soe.ucsc.edu/gbdb/hg19/html/description.html
    if chrom == "MT" and size == CHROM_SIZES[38]["MT"]:
        builds.add(37)
    return builds


def decode_alleles(ref: str, alt: str) -> list[str]:
    """Return normalized alleles in VCF index order."""
    # Some VCFs use GT index 1 with dot or empty ALT to encode a missing allele.
    alts = (alt or ".").split(",")
    if len(alts) == 2 and alts[-1] == "<NON_REF>":
        alts[-1] = "."
    return [ref, *(_NORMALIZED_ALLELES.get(allele, allele) for allele in alts)]


def decode_genotype(value: str, alleles: list[str]) -> tuple[str | None, bool]:
    """Decode a one- or two-copy call, validating all visible allele indices."""
    indices = value.replace(PHASED, UNPHASED).split(UNPHASED)
    if len(indices) > 2:
        raise ParseError(f"GT {value!r} has more than two alleles")

    genotype = []
    for index in indices:
        if index == ".":
            genotype.append(".")
            continue
        allele_index = int(index) if _ALLELE_INDEX.fullmatch(index) else -1
        if not 0 <= allele_index < len(alleles):
            raise ParseError(f"GT {value!r} has an invalid allele index {index!r}")
        genotype.append(alleles[allele_index])

    if "." in genotype:
        return None, False
    return "".join(genotype), PHASED in value


def encode_call(
    ref: str, genotype: str, phased: bool, alt_unavailable: str
) -> tuple[str, str]:
    """Return ALT and GT for a normalized genotype."""
    encoded = [SYMBOLIC_ALLELES.get(allele, allele) for allele in genotype]
    alternates = sorted(set(encoded) - {ref})
    alt = ",".join(alternates) if alternates else alt_unavailable
    alleles = [ref, *alternates]
    separator = PHASED if phased else UNPHASED
    call = encoded if len(encoded) == 2 else encoded[:1]
    return alt, separator.join(str(alleles.index(allele)) for allele in call)


def reference_bases(
    sequence: ReferenceSequence, positions: pd.Series[int]
) -> tuple[list[str], npt.NDArray[np.bool_]]:
    """Return bases and a mask of 1-based positions inside the loaded reference.

    Positions outside the reference have base N.
    """
    offsets = positions.to_numpy(dtype=np.int64) - sequence.start
    bases = sequence.sequence
    inside = (offsets >= 0) & (offsets < len(bases))
    return [
        chr(bases[i]) if valid else "N"
        for i, valid in zip(offsets, inside, strict=True)
    ], inside
