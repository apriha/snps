"""Fixture-backed ``ResourceProvider`` for offline tests (no network, no mocks)."""

import atexit
import shutil
import tempfile
from contextlib import contextmanager
from pathlib import Path

from snps.resources import Resources, _provider
from snps.utils import gzip_file
from tests.support.data import PAR_EFFECTS, standard_assembly_mappings

_TESTS_DIR = Path(__file__).resolve().parent.parent
_RESOURCES_DIR = _TESTS_DIR / "resources"
_INPUT_DIR = _TESTS_DIR / "input"

# committed raw fixtures served in place of downloads, keyed by cache name
_FIXTURES = {
    "gsa_rsid_map.txt.gz": "gsa_rsid_map.txt",
    "gsa_chrpos_map.txt.gz": "gsa_chrpos_map.txt",
    "dbsnp_151_37_reverse.txt.gz": "dbsnp_151_37_reverse.txt",
    "chip_clusters.tsv.gz": "chip_clusters.tsv",
    "low_quality_snps.tsv.gz": "low_quality_snps.tsv",
}

# shared cache dir so committed fixtures are gzipped once and reused across instances
_CACHE_DIR = tempfile.mkdtemp(prefix="snps-fake-resources-")
atexit.register(shutil.rmtree, _CACHE_DIR, ignore_errors=True)

_PAR_LOOKUPS = {e["refsnp_id"]: e for e in PAR_EFFECTS}


class FakeResources(Resources):
    """Offline ``ResourceProvider`` backed by committed fixtures.

    Inherits all parsing / transforms / aggregators from :class:`~snps.resources.Resources`
    and overrides only the byte source (``_fetch``), the two REST-built methods
    (``get_assembly_mapping_data``, ``get_par_lookup``) and the two tables that tests
    inject. Optional keyword arguments inject pre-built data for tests that need
    specific resources.

    Parameters
    ----------
    chip_clusters : pandas.DataFrame, optional
        value returned by ``get_chip_clusters`` (defaults to the committed fixture)
    low_quality_snps : pandas.DataFrame, optional
        value returned by ``get_low_quality_snps`` (defaults to the committed fixture)
    assembly_mapping_data : dict or callable, optional
        value returned by ``get_assembly_mapping_data``; a callable is invoked with
        ``(source_assembly, target_assembly)`` (defaults to the standard test mappings)
    cache_dir : str or os.PathLike, optional
        cache directory used when gzipping committed fixtures (defaults to a shared tmp dir)
    """

    def __init__(
        self,
        *,
        chip_clusters=None,
        low_quality_snps=None,
        assembly_mapping_data=None,
        cache_dir=None,
    ):
        super().__init__(cache_dir=cache_dir or _CACHE_DIR)
        self._chip_clusters = chip_clusters
        self._low_quality_snps = low_quality_snps
        self._assembly_mapping_data = assembly_mapping_data

    def _fetch(self, resource):
        if resource.name.startswith("fasta/"):
            src = _INPUT_DIR / "generic.fa"
        else:
            src = _RESOURCES_DIR / _FIXTURES[resource.name]

        destination = self._cache_dir / resource.name
        destination.parent.mkdir(parents=True, exist_ok=True)
        if not destination.exists():
            gzip_file(src, destination)
        return destination

    def get_chip_clusters(self):
        if self._chip_clusters is not None:
            return self._chip_clusters
        return super().get_chip_clusters()

    def get_low_quality_snps(self):
        if self._low_quality_snps is not None:
            return self._low_quality_snps
        return super().get_low_quality_snps()

    def get_assembly_mapping_data(self, source_assembly, target_assembly):
        if self._assembly_mapping_data is not None:
            data = self._assembly_mapping_data
            if callable(data):
                return data(source_assembly, target_assembly)
            return data
        return standard_assembly_mappings().get((source_assembly, target_assembly), {})

    def get_par_lookup(self, rsid):
        snapshot = _PAR_LOOKUPS.get(rsid.split("rs")[1])
        if snapshot is None:
            return None
        if "merged_snapshot_data" in snapshot:
            merged = "rs" + snapshot["merged_snapshot_data"]["merged_into"][0]
            return self.get_par_lookup(merged)
        if "nosnppos_snapshot_data" in snapshot:
            return None
        return snapshot


@contextmanager
def default_provider_as(provider):
    """Make ``provider`` the default resource provider inside a ``with`` block."""
    previous = _provider._default
    _provider._default = provider
    try:
        yield
    finally:
        _provider._default = previous
