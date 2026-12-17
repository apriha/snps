"""Shared, committed test support for the suite.

It holds a fixture-backed resource provider, canned data, raw data file cases
(``cases``), inputs built from them (``inputs``), helpers for files that tests
write (``files``) and fakes for the network (``network``).
"""

from tests.support.data import (
    GRCh37_GRCh38,
    GRCh37_GRCh38_PAR,
    GRCh37_NCBI36,
    NCBI36_GRCh37,
    chip_clusters_df,
    get_test_assembly_mapping_data,
    low_quality_snps_df,
    standard_assembly_mappings,
)
from tests.support.fake_resources import FakeResources, default_provider_as

__all__ = [
    "FakeResources",
    "GRCh37_GRCh38",
    "GRCh37_GRCh38_PAR",
    "GRCh37_NCBI36",
    "NCBI36_GRCh37",
    "chip_clusters_df",
    "default_provider_as",
    "get_test_assembly_mapping_data",
    "low_quality_snps_df",
    "standard_assembly_mappings",
]
