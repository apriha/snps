"""Interface through which ``snps`` obtains external resources."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from typing import Literal, Protocol, TypedDict

import pandas as pd

from snps.constants import REFERENCE_SEQUENCE_CHROMS
from snps.resources._reference import ReferenceSequence


class MappingEndpoint(TypedDict):
    """Source or target region with 1-based chromosome positions, including both endpoints."""

    start: int
    end: int
    seq_region_name: str
    strand: Literal[-1, 1]


class MappingBlock(TypedDict):
    """Region of the source assembly and the region it maps to."""

    original: MappingEndpoint
    mapped: MappingEndpoint


class ChromosomeMapping(TypedDict):
    """Assembly mapping blocks of one chromosome, in the resource's order."""

    mappings: list[MappingBlock]


class ResourceProvider(Protocol):
    """Provide the external data used by ``snps``.

    Implementations must raise :class:`~snps.exceptions.ResourceError`
    when they cannot obtain a requested resource.
    """

    def get_assembly_mapping_data(
        self, source_assembly: str, target_assembly: str
    ) -> Mapping[str, ChromosomeMapping]:
        """Return the mapping from one assembly to another, by chromosome."""

    def get_reference_sequences(
        self,
        assembly: str = "GRCh37",
        chroms: Iterable[str] = REFERENCE_SEQUENCE_CHROMS,
    ) -> Mapping[str, ReferenceSequence]:
        """Return the reference sequences of ``chroms`` in ``assembly``, by chromosome."""

    def get_chip_clusters(self) -> pd.DataFrame:
        """Return the chip clusters associated with each locus."""

    def get_low_quality_snps(self) -> pd.DataFrame:
        """Return the low quality loci of each chip cluster."""

    def get_gsa_rsid(self) -> pd.DataFrame:
        """Return the map from Global Screening Array SNP names to rsIDs."""

    def get_gsa_chrpos(self) -> pd.DataFrame:
        """Return the map from Global Screening Array SNP names to positions."""

    def get_dbsnp_151_37_reverse(self) -> pd.DataFrame:
        """Return the rsIDs on the reverse strand in dbSNP 151 and lower."""

    def get_par_lookup(self, rsid: str) -> Mapping[str, object] | None:
        """Return the RefSNP snapshot of a PAR SNP, or None if it has no position."""
