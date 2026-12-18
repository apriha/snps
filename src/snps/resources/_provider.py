"""Pooch-backed resource provider and the default provider."""

from __future__ import annotations

import contextlib
import gzip
import io
import itertools
import json
import logging
import os
import tarfile
import tempfile
import threading
import zlib
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import TypeGuard, TypeVar

import numpy as np
import pandas as pd
import pooch

from snps.constants import REFERENCE_SEQUENCE_CHROMS
from snps.exceptions import ResourceError
from snps.resources._protocol import ChromosomeMapping, ResourceProvider
from snps.resources._reference import ReferenceSequence
from snps.resources._rest import RestClient
from snps.resources._table import (
    CHIP_CLUSTERS,
    DBSNP_151_37_REVERSE,
    GSA_CHRPOS_MAP,
    GSA_RSID_MAP,
    LOW_QUALITY_SNPS,
    REFERENCE_SEQUENCES,
    Resource,
)
from snps.resources._variation import VariationClient

logger = logging.getLogger(__name__)

_ENSEMBL_SERVER = "https://rest.ensembl.org"

# The largest position that snps stores.
_MAX_POSITION = int(np.iinfo(np.uint32).max)

T = TypeVar("T")


def _download(url: str, output_file: str, pooch_instance: pooch.Pooch | None) -> None:
    """Download ``url`` to ``output_file``."""
    pooch.HTTPDownloader(timeout=30)(url, output_file, pooch_instance)


def fetch(resource: Resource[object], cache_dir: Path) -> Path:
    """Return the path of ``resource`` in ``cache_dir``, downloading it if needed.

    A cached file is downloaded again if its hash differs from the known hash.

    Raises
    ------
    ResourceError
        if the file could not be downloaded or stored, or its hash differs from
        the known hash
    """
    destination = cache_dir / resource.name
    try:
        pooch.retrieve(
            resource.url,
            known_hash=resource.known_hash,
            fname=destination.name,
            path=destination.parent,
            downloader=_download,
        )
    except (OSError, ValueError) as error:
        raise ResourceError(
            f"Cannot fetch {resource.name} from {resource.url} ({error}); check the "
            f"network connection and that {cache_dir} can be written to, or place a "
            f"copy of the file matching {resource.known_hash} at {destination}"
        ) from error
    return destination


def _is_chromosome_mapping(value: object, chrom: str) -> TypeGuard[ChromosomeMapping]:
    """Return True if ``value`` is a well-formed assembly map of chromosome ``chrom``.

    Every block must map a region of ``chrom``, and both regions of a block need a
    ``start`` and ``end`` from 1 to the largest position that ``snps`` stores
    (2**32 - 1). A start after the end is allowed: Ensembl returns such blocks, and
    remapping never matches a position in them. Keys other than those of
    ``ChromosomeMapping``, ``MappingBlock`` and ``MappingEndpoint`` are allowed.
    """
    if not isinstance(value, dict) or not isinstance(value.get("mappings"), list):
        return False
    for block in value["mappings"]:
        if not isinstance(block, dict):
            return False
        for endpoint in (block.get("original"), block.get("mapped")):
            if not (
                isinstance(endpoint, dict)
                and all(
                    isinstance(endpoint.get(key), int)
                    and not isinstance(endpoint.get(key), bool)
                    for key in ("start", "end", "strand")
                )
                and endpoint["strand"] in (-1, 1)
                and 1 <= endpoint["start"] <= _MAX_POSITION
                and 1 <= endpoint["end"] <= _MAX_POSITION
                and isinstance(endpoint.get("seq_region_name"), str)
            ):
                return False
        if block["original"]["seq_region_name"] != chrom:
            return False
    return True


def _requested_chroms(chroms: Iterable[str]) -> list[str]:
    """Return ``chroms`` in order without repeats; a string is one chromosome."""
    return [chroms] if isinstance(chroms, str) else list(dict.fromkeys(chroms))


class Resources:
    """Fetch and cache reference sequences, assembly maps and lookup tables.

    By default, ``snps`` shares one ``Resources`` instance. Downloaded files are
    checked against recorded SHA-256 hashes; assembly maps, which are built from
    Ensembl REST responses, are checked by their structure. A cached file that fails
    its check is downloaded again, and a cached assembly map that fails its check is
    built again.

    For offline use, call :meth:`get_all_resources` to cache assembly maps
    and lookup tables, and :meth:`get_all_reference_sequences` to cache
    reference sequences. RefSNP lookups require network access.
    """

    def __init__(self, cache_dir: str | os.PathLike[str] | None = None) -> None:
        """Initialize a ``Resources`` object.

        Parameters
        ----------
        cache_dir : str or os.PathLike, optional
            Directory for downloaded resources. Defaults to ``SNPS_DATA_DIR``
            if set, otherwise to the platform's cache directory for ``snps``.
        """
        if cache_dir is None:
            cache_dir = os.environ.get("SNPS_DATA_DIR") or pooch.os_cache("snps")
        self._cache_dir = Path(os.path.abspath(cache_dir))
        self._ensembl_rest_client = RestClient(
            server=_ENSEMBL_SERVER, requests_per_second=15
        )
        self._variation_client = VariationClient()
        self._tables: dict[str, pd.DataFrame] = {}

    def __getstate__(self) -> object:
        # Copies and pickles leave out the loaded tables: copied providers and worker
        # processes reload them from the cache directory, and cannot change this
        # provider's tables.
        state = super().__getstate__()
        if isinstance(state, tuple):  # (attributes, slots) for a subclass with slots
            attributes, slots = state
            return {**attributes, "_tables": {}}, slots
        assert isinstance(state, dict)
        return {**state, "_tables": {}}

    def get_reference_sequences(
        self,
        assembly: str = "GRCh37",
        chroms: Iterable[str] = REFERENCE_SEQUENCE_CHROMS,
    ) -> Mapping[str, ReferenceSequence]:
        """Download and load the Ensembl FASTA files of the requested chromosomes.

        Parameters
        ----------
        assembly : {'NCBI36', 'GRCh37', 'GRCh38'}
            reference sequence assembly
        chroms : iterable of str, or str
            reference sequence chromosomes, or one chromosome as a string

        Raises
        ------
        ValueError
            if ``assembly`` is not one of the above, or a chromosome has no reference
            sequence
        ResourceError
            if a reference sequence file could not be downloaded or verified

        Notes
        -----
        Downloading a complete assembly can require more than 800 MB.

        Each call verifies the SHA-256 hash of every requested FASTA file.
        Reading the bases later, including after :meth:`ReferenceSequence.clear`,
        does not repeat this check.
        """
        chroms = _requested_chroms(chroms)
        files = REFERENCE_SEQUENCES.get(assembly)
        if files is None:
            raise ValueError(
                f"No reference sequences for assembly {assembly!r}; "
                f"use one of {', '.join(REFERENCE_SEQUENCES)}"
            )
        for chrom in chroms:
            if chrom not in files:
                raise ValueError(
                    f"No reference sequence for chromosome {chrom!r}; "
                    f"use one of {', '.join(REFERENCE_SEQUENCE_CHROMS)}"
                )

        return {chrom: self._load(files[chrom]) for chrom in chroms}

    def get_assembly_mapping_data(
        self, source_assembly: str, target_assembly: str
    ) -> Mapping[str, ChromosomeMapping]:
        """Load the assembly map, building it from the Ensembl REST API on first use.

        A cached assembly map that cannot be read or fails validation is built again.

        Parameters
        ----------
        source_assembly : {'NCBI36', 'GRCh37', 'GRCh38'}
            assembly to remap from
        target_assembly : {'NCBI36', 'GRCh37', 'GRCh38'}
            assembly to remap to

        Raises
        ------
        ResourceError
            if the assembly map had to be built and could not be fetched, validated,
            saved or read back

        References
        ----------
        1. Ensembl, Assembly Map Endpoint,
           https://rest.ensembl.org/documentation/info/assembly_map
        """
        destination = self._cache_dir / f"{source_assembly}_{target_assembly}.tar.gz"
        if os.path.exists(destination):
            try:
                return self._load_assembly_mapping_data(destination)
            except ResourceError as error:
                logger.warning(f"{error}; downloading it again")
        else:
            logger.info(f"Downloading {destination}")

        self._download_assembly_mapping_data(
            destination, source_assembly, target_assembly
        )
        return self._load_assembly_mapping_data(destination)

    def create_example_datasets(self, output_dir: str | None = None) -> list[str]:
        """Create two sample genotype files for demonstrating merges and remapping.

        Parameters
        ----------
        output_dir : str, optional
            Output directory. Defaults to the resource cache directory.

        Returns
        -------
        list of str
            Paths to the 23andMe and FamilyTreeDNA files, respectively.
        """
        from snps.io.generator import SyntheticSNPGenerator

        if output_dir is None:
            output_dir = str(self._cache_dir)

        Path(output_dir).mkdir(parents=True, exist_ok=True)

        gen = SyntheticSNPGenerator(build=37, seed=47)
        path1, path2 = gen.create_example_dataset_pair(output_dir)

        return [path1, path2]

    def get_all_resources(self) -> Mapping[str, object]:
        """Cache and return assembly maps and lookup tables.

        Returns
        -------
        mapping of str to object
            assembly mapping data of each pair of assemblies, the resources for
            reading Global Screening Array files, chip clusters and low quality SNPs

        Raises
        ------
        ResourceError
            if an assembly map or lookup table could not be obtained

        Notes
        -----
        For reference sequences, use :meth:`get_all_reference_sequences`.
        """
        resources: dict[str, object] = {}
        for source, target in itertools.permutations(REFERENCE_SEQUENCES, 2):
            resources[source + "_" + target] = self.get_assembly_mapping_data(
                source, target
            )
        resources["gsa_resources"] = {
            "rsid_map": self.get_gsa_rsid(),
            "chrpos_map": self.get_gsa_chrpos(),
            "dbsnp_151_37_reverse": self.get_dbsnp_151_37_reverse(),
        }
        resources["chip_clusters"] = self.get_chip_clusters()
        resources["low_quality_snps"] = self.get_low_quality_snps()
        return resources

    def get_all_reference_sequences(
        self, *, chroms: Iterable[str] = REFERENCE_SEQUENCE_CHROMS
    ) -> Mapping[str, Mapping[str, ReferenceSequence]]:
        """Return the requested reference sequences for all three assemblies.

        Parameters
        ----------
        chroms : iterable of str, or str
            as for :meth:`get_reference_sequences`

        Returns
        -------
        mapping of str to mapping of str to ReferenceSequence
            reference sequences of each assembly, by chromosome

        Raises
        ------
        ValueError
            if a chromosome has no reference sequence
        ResourceError
            if a reference sequence file could not be downloaded or verified

        Notes
        -----
        Downloading all three assemblies can require more than 2.5 GB.
        """
        chroms = _requested_chroms(chroms)
        return {
            assembly: self.get_reference_sequences(assembly, chroms)
            for assembly in REFERENCE_SEQUENCES
        }

    def get_chip_clusters(self) -> pd.DataFrame:
        """Download and load the chip clusters table from Zenodo.

        References
        ----------
        1. Chang Lu, Bastian Greshake Tzovaras, Julian Gough, A survey of
           direct-to-consumer genotype data, and quality control tool
           (GenomePrep) for research, Computational and Structural
           Biotechnology Journal, Volume 19, 2021, Pages 3747-3754, ISSN
           2001-0370, https://doi.org/10.1016/j.csbj.2021.06.040.
        2. Lu, Tzovaras, & Gough. (2021). OpenSNP data-freeze of 5,393
           (19.10.2020) [Data set]. In Computational and Structural
           Biotechnology Journal. Zenodo.
           https://doi.org/10.1016/j.csbj.2021.06.040,
           https://zenodo.org/records/5047472
        """
        return self._table(CHIP_CLUSTERS)

    def get_low_quality_snps(self) -> pd.DataFrame:
        """Download and load the low quality SNPs table from Zenodo.

        References
        ----------
        1. Chang Lu, Bastian Greshake Tzovaras, Julian Gough, A survey of
           direct-to-consumer genotype data, and quality control tool
           (GenomePrep) for research, Computational and Structural
           Biotechnology Journal, Volume 19, 2021, Pages 3747-3754, ISSN
           2001-0370, https://doi.org/10.1016/j.csbj.2021.06.040.
        2. Lu, Tzovaras, & Gough. (2021). OpenSNP data-freeze of 5,393
           (19.10.2020) [Data set]. In Computational and Structural
           Biotechnology Journal. Zenodo.
           https://doi.org/10.1016/j.csbj.2021.06.040,
           https://zenodo.org/records/5047472
        """
        return self._table(LOW_QUALITY_SNPS)

    def get_dbsnp_151_37_reverse(self) -> pd.DataFrame:
        """Download and load the reverse-strand rsIDs derived from dbSNP 151.

        References
        ----------
        1. Sherry ST, Ward MH, Kholodov M, Baker J, Phan L, Smigielski EM, Sirotkin K.
           dbSNP: the NCBI database of genetic variation. Nucleic Acids Res. 2001 Jan 1;
           29(1):308-11.
        2. Database of Single Nucleotide Polymorphisms (dbSNP). Bethesda (MD): National Center
           for Biotechnology Information, National Library of Medicine. (dbSNP Build ID: 151).
           Available from: http://www.ncbi.nlm.nih.gov/SNP/
        """
        return self._table(DBSNP_151_37_REVERSE)

    @staticmethod
    def _load_assembly_mapping_data(path: Path) -> dict[str, ChromosomeMapping]:
        """Read and validate a cached assembly map.

        Parameters
        ----------
        path : pathlib.Path
            path to compressed archive with assembly mapping data

        Returns
        -------
        dict of str to ChromosomeMapping
            assembly map of each chromosome

        Raises
        ------
        ResourceError
            if the archive could not be read, does not hold exactly one file per
            chromosome, or holds a malformed assembly map
        """
        assembly_mapping_data: dict[str, ChromosomeMapping] = {}
        expected_names = sorted(f"{chrom}.json" for chrom in REFERENCE_SEQUENCE_CHROMS)
        try:
            # tarfile can stop before the gzip trailer. Decompress first to verify the
            # CRC-32 and uncompressed size.
            archive = io.BytesIO(gzip.decompress(path.read_bytes()))
            with tarfile.open(fileobj=archive, mode="r:") as tar:
                members = tar.getmembers()
                if not all(member.isfile() for member in members):
                    raise ValueError("archive holds a member that is not a file")
                if sorted(member.name for member in members) != expected_names:
                    raise ValueError("archive does not hold one file per chromosome")
                for member in members:
                    tar_file = tar.extractfile(member)
                    assert tar_file is not None
                    with tar_file:
                        data = json.load(tar_file)
                    chrom = member.name.removesuffix(".json")
                    if not _is_chromosome_mapping(data, chrom):
                        raise ValueError(f"{member.name} is malformed")
                    assembly_mapping_data[chrom] = data
        except (
            OSError,
            EOFError,
            tarfile.TarError,
            zlib.error,
            ValueError,
            OverflowError,
            RecursionError,
        ) as error:
            raise ResourceError(
                f"Cannot read assembly mapping data from {path}"
            ) from error

        return assembly_mapping_data

    def _download_assembly_mapping_data(
        self,
        destination: Path,
        source_assembly: str,
        target_assembly: str,
    ) -> None:
        # Publish the archive only after every chromosome map passes validation.
        tmp_path: Path | None = None
        try:
            self._cache_dir.mkdir(parents=True, exist_ok=True)
            fd, tmp_name = tempfile.mkstemp(dir=self._cache_dir, suffix=".tar.gz")
            os.close(fd)
            tmp_path = Path(tmp_name)
            with tarfile.open(tmp_path, mode="w:gz") as out_tar:
                for chrom in REFERENCE_SEQUENCE_CHROMS:
                    map_endpoint = (
                        f"/map/human/{source_assembly}/{chrom}/{target_assembly}?"
                    )

                    response = self._ensembl_rest_client.get_json(map_endpoint)
                    if not _is_chromosome_mapping(response, chrom):
                        raise ResourceError(
                            f"GET {_ENSEMBL_SERVER}{map_endpoint} returned a malformed "
                            f"assembly map for chromosome {chrom}; try again later"
                        )
                    data = json.dumps(response).encode("utf-8")
                    info = tarfile.TarInfo(chrom + ".json")
                    info.size = len(data)
                    out_tar.addfile(info, io.BytesIO(data))

            tmp_path.replace(destination)
            tmp_path = None
        except OSError as error:
            raise ResourceError(
                f"Cannot write {destination}; check that the cache directory "
                f"{self._cache_dir} can be written to"
            ) from error
        finally:
            if tmp_path is not None:
                # Preserve the original error if cleanup fails.
                with contextlib.suppress(OSError):
                    tmp_path.unlink(missing_ok=True)

    def get_gsa_rsid(self) -> pd.DataFrame:
        """Download and load the GSA rsID map derived from Illumina's product files.

        References
        ----------
        1. Illumina, Infinium Global Screening Array v2.0 product files,
           https://support.illumina.com/downloads/infinium-global-screening-array-v2-0-product-files.html
        """
        return self._table(GSA_RSID_MAP)

    def get_gsa_chrpos(self) -> pd.DataFrame:
        """Download and load the GSA position map derived from Illumina's product files.

        References
        ----------
        1. Illumina, Infinium Global Screening Array v2.0 product files,
           https://support.illumina.com/downloads/infinium-global-screening-array-v2-0-product-files.html
        """
        return self._table(GSA_CHRPOS_MAP)

    def get_par_lookup(self, rsid: str) -> Mapping[str, object] | None:
        """Look up a PAR SNP with the NCBI Variation Services RefSNP API.

        If a record has multiple merge targets, follow the first.

        Parameters
        ----------
        rsid : str
            rsID to look up (e.g., "rs28736870")

        Raises
        ------
        ResourceError
            if a snapshot could not be fetched or its merge or placement data was malformed

        References
        ----------
        1. National Center for Biotechnology Information, Variation Services, RefSNP,
           https://api.ncbi.nlm.nih.gov/variation/v0/
        """
        return self._variation_client.get_par_lookup(rsid)

    def _fetch(self, resource: Resource[object]) -> Path:
        """Return the path of the cached file of ``resource``, downloading if needed."""
        return fetch(resource, self._cache_dir)

    def _load(self, resource: Resource[T]) -> T:
        """Return ``resource`` loaded from its cached file, downloading if needed."""
        path = self._fetch(resource)
        try:
            return resource.load(path)
        except (
            OSError,
            EOFError,
            zlib.error,
            ValueError,
            KeyError,
            IndexError,
            TypeError,
        ) as error:
            raise ResourceError(
                f"Cannot load {resource.name} from {path} ({error})"
            ) from error

    def _table(self, resource: Resource[pd.DataFrame]) -> pd.DataFrame:
        """Return the table of ``resource``, loading it on first use."""
        if resource.name not in self._tables:
            self._tables[resource.name] = self._load(resource)
        return self._tables[resource.name]


_default: ResourceProvider | None = None
_default_lock = threading.Lock()


def default_provider() -> ResourceProvider:
    """Return the shared resource provider, creating it on first use."""
    global _default
    with _default_lock:
        if _default is None:
            _default = Resources()
        return _default
