"""Tests for downloaded resources: the file table, fetching, and assembly maps.

Nothing here uses the network. File downloads, the Ensembl REST transport and the REST
client's clock are replaced with fakes that fail the test when called unexpectedly.
"""

import copy
import dataclasses
import gzip
import io
import json
import logging
import pickle
import re
import tarfile
import threading
import time
from pathlib import Path

import pandas as pd
import pytest

from snps.exceptions import ResourceError
from snps.io.vcf.writer import Options, _Task
from snps.resources import Resources, _provider
from snps.resources._table import CHIP_CLUSTERS, FILES, Resource
from tests.support.data import CHROMOSOMES, GRCH37_MT_URL
from tests.support.files import files_in, sha256
from tests.support.network import FakeTransport, serve_downloads

NAME = "sub/x.txt.gz"
URL = "https://example.invalid/x.txt.gz"
SERVED = b"synthetic resource bytes\n"

TABLES = {
    "chip_clusters.tsv.gz": "https://zenodo.org/records/5047472/files/the_list.tsv.gz",
    "low_quality_snps.tsv.gz": (
        "https://zenodo.org/records/5047472/files/badalleles.tsv.gz"
    ),
    "dbsnp_151_37_reverse.txt.gz": (
        "https://sano-public.s3.eu-west-2.amazonaws.com/dbsnp151.b37.snps_reverse.txt.gz"
    ),
    "gsa_rsid_map.txt.gz": (
        "https://sano-public.s3.eu-west-2.amazonaws.com/gsa_rsid_map.txt.gz"
    ),
    "gsa_chrpos_map.txt.gz": (
        "https://sano-public.s3.eu-west-2.amazonaws.com/gsa_chrpos_map.txt.gz"
    ),
}

# Ensembl FASTA location per assembly: (directory under /pub/, release part of the
# file name).
FASTA_RELEASES = {
    "NCBI36": ("release-54", "54."),
    "GRCh37": ("grch37/release-96", ""),
    "GRCh38": ("release-96", ""),
}

ARCHIVE = "NCBI36_GRCh37.tar.gz"
CHROMOSOME_1_URL = "https://rest.ensembl.org/map/human/NCBI36/1/GRCh37?"

# A block of chromosome 2, the member that archive_with_bad_chromosome changes.
EXAMPLE_BLOCK = {
    "original": {
        "seq_region_name": "2",
        "strand": 1,
        "start": 1,
        "end": 100,
        "assembly": "NCBI36",
        "coord_system": "chromosome",
    },
    "mapped": {
        "seq_region_name": "2",
        "strand": -1,
        "start": 501,
        "end": 600,
        "assembly": "GRCh37",
        "coord_system": "chromosome",
    },
}

# Ensembl returns some blocks with start after end, such as this GRCh38 -> GRCh37 one.
INVERTED_BLOCK = {
    "original": {
        "seq_region_name": "1",
        "strand": 1,
        "start": 31551463,
        "end": 31481040,
    },
    "mapped": {"seq_region_name": "1", "strand": 1, "start": 32024309, "end": 31953886},
}

MISSING = object()


def json_bytes(obj):
    return json.dumps(obj).encode()


def synthetic_resource():
    return Resource(name=NAME, url=URL, known_hash=sha256(SERVED), load=Path.read_bytes)


def serve_rest(monkeypatch, *responses):
    """Replace the Ensembl REST transport and its clock; return the fake transport.

    Each request gets the next response: bytes are the body, an exception is raised. A
    request with no response left fails the test.
    """
    transport = FakeTransport().install(monkeypatch)
    for response in responses:
        if isinstance(response, BaseException):
            transport.queue_error(response)
        else:
            transport.queue_bytes(response)
    return transport


def archive_bytes(members):
    """A gzip-compressed tar holding ``members``: a dict or (name, content) pairs.

    Bytes content makes a regular file; a ``tarfile.TarInfo`` is added under ``name``
    as it is.
    """
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w:gz") as tar:
        items = members.items() if isinstance(members, dict) else members
        for name, content in items:
            if isinstance(content, tarfile.TarInfo):
                content.name = name
                tar.addfile(content)
            else:
                info = tarfile.TarInfo(name)
                info.size = len(content)
                tar.addfile(info, io.BytesIO(content))
    return buffer.getvalue()


def link_to(target, link_type):
    """An archive member that links to ``target`` instead of holding a file."""
    info = tarfile.TarInfo()
    info.type = link_type
    info.linkname = target
    return info


def oversized_member():
    """An archive member whose PAX header gives a size too large for a file offset."""
    info = tarfile.TarInfo()
    info.pax_headers = {"size": str(2**63)}
    return info


def complete_members(chromosomes):
    """Members for all 25 chromosomes, from ``chromosomes`` or else with no blocks."""
    return {
        f"{chrom}.json": json_bytes(chromosomes.get(chrom, {"mappings": []}))
        for chrom in CHROMOSOMES
    }


def altered_crc(data):
    """Return a copy of the gzip stream with its CRC-32 bits inverted."""
    return data[:-8] + bytes(byte ^ 0xFF for byte in data[-8:-4]) + data[-4:]


def corrupted_deflate(data):
    """Return a copy of the gzip stream whose first deflate block has a reserved type."""
    # With no optional header fields (FLG byte 0), the header is 10 bytes long.
    assert data[3] == 0
    return data[:10] + bytes([data[10] | 0b110]) + data[11:]


def complete_members_except(name):
    """Members for every chromosome but the one in member ``name``, as pairs."""
    return [item for item in complete_members({}).items() if item[0] != name]


def cached_chromosomes():
    """Two chromosomes as Ensembl may send them: key order varies, extra keys appear,
    and a block can start after it ends."""
    return {
        "1": {
            "mappings": [
                {
                    "original": {
                        "seq_region_name": "1",
                        "strand": 1,
                        "start": 1001,
                        "end": 2000,
                        "assembly": "NCBI36",
                        "coord_system": "chromosome",
                    },
                    "mapped": {
                        "seq_region_name": "1",
                        "strand": -1,
                        "start": 5001,
                        "end": 6000,
                        "assembly": "GRCh37",
                        "coord_system": "chromosome",
                    },
                },
                {
                    "mapped": {
                        "end": 600,
                        "coord_system": "chromosome",
                        "start": 501,
                        "assembly": "GRCh37",
                        "strand": 1,
                        "seq_region_name": "1",
                    },
                    "original": {
                        "coord_system": "chromosome",
                        "end": 100,
                        "strand": 1,
                        "assembly": "NCBI36",
                        "seq_region_name": "1",
                        "start": 1,
                    },
                },
                copy.deepcopy(INVERTED_BLOCK),
            ]
        },
        "X": {
            "mappings": [
                {
                    "original": {
                        "strand": -1,
                        "end": 400,
                        "start": 301,
                        "seq_region_name": "X",
                    },
                    "mapped": {
                        "start": 701,
                        "seq_region_name": "X",
                        "assembly": "GRCh37",
                        "end": 800,
                        "strand": 1,
                    },
                }
            ]
        },
    }


def changed_chromosome(keys, value):
    """The example chromosome with the item at ``keys`` set to ``value`` (or removed)."""
    chromosome = {"mappings": [copy.deepcopy(EXAMPLE_BLOCK)]}
    *parents, last = keys
    target = chromosome
    for key in parents:
        target = target[key]
    if value is MISSING:
        del target[last]
    else:
        target[last] = value
    return chromosome


def archive_with_bad_chromosome(keys, value):
    """A complete archive whose second member, chromosome 2, is malformed."""
    members = complete_members(cached_chromosomes())
    members["2.json"] = json_bytes(changed_chromosome(keys, value))
    return archive_bytes(members)


def archive_members(path):
    """The parsed JSON object of each member of the archive at ``path``, by name."""
    with tarfile.open(path, "r:gz") as tar:
        return {
            member.name: json.load(tar.extractfile(member))
            for member in tar.getmembers()
        }


def assert_archive_cached(tmp_path, monkeypatch, served):
    """The cached archive holds ``served``, and a new provider reads it offline."""
    assert archive_members(tmp_path / ARCHIVE) == {
        f"{chrom}.json": served[chrom] for chrom in CHROMOSOMES
    }
    transport = serve_rest(monkeypatch)
    again = Resources(cache_dir=tmp_path).get_assembly_mapping_data("NCBI36", "GRCh37")
    assert dict(again) == served
    assert transport.urls == []


def rest_chromosome(index, chrom):
    """One synthetic block for ``chrom``; odd indexes list every key in reverse order."""
    original = {
        "seq_region_name": chrom,
        "strand": 1,
        "start": 1000 * index + 1,
        "end": 1000 * index + 100,
        "assembly": "NCBI36",
        "coord_system": "chromosome",
    }
    mapped = {
        "seq_region_name": chrom,
        "strand": -1 if index % 2 else 1,
        "start": 1000 * index + 501,
        "end": 1000 * index + 600,
        "assembly": "GRCh37",
        "coord_system": "chromosome",
    }
    if index % 2:
        block = {
            "mapped": dict(reversed(mapped.items())),
            "original": dict(reversed(original.items())),
        }
    else:
        block = {"original": original, "mapped": mapped}
    return {"mappings": [block]}


def rest_chromosomes():
    """A synthetic REST response for every chromosome, by chromosome."""
    return {
        chrom: rest_chromosome(index, chrom) for index, chrom in enumerate(CHROMOSOMES)
    }


def test_fetch_downloads_missing_file(tmp_path, monkeypatch):
    downloads = serve_downloads(monkeypatch, SERVED)

    path = _provider.fetch(synthetic_resource(), tmp_path)

    assert path == tmp_path / "sub" / "x.txt.gz"
    assert path.read_bytes() == SERVED
    assert downloads.urls == [URL]


def test_fetch_returns_cached_file_with_matching_hash(tmp_path, monkeypatch):
    destination = tmp_path / "sub" / "x.txt.gz"
    destination.parent.mkdir()
    destination.write_bytes(SERVED)
    downloads = serve_downloads(monkeypatch)

    path = _provider.fetch(synthetic_resource(), tmp_path)

    assert path == destination
    assert path.read_bytes() == SERVED
    assert downloads.urls == []


def test_fetch_replaces_cached_file_with_wrong_hash(tmp_path, monkeypatch):
    destination = tmp_path / "sub" / "x.txt.gz"
    destination.parent.mkdir()
    destination.write_bytes(b"stale bytes\n")
    downloads = serve_downloads(monkeypatch, SERVED)

    path = _provider.fetch(synthetic_resource(), tmp_path)

    assert path == destination
    assert destination.read_bytes() == SERVED
    assert downloads.urls == [URL]


def test_fetch_rejects_download_with_wrong_hash(tmp_path, monkeypatch):
    downloads = serve_downloads(monkeypatch, b"tampered bytes\n")

    with pytest.raises(ResourceError) as excinfo:
        _provider.fetch(synthetic_resource(), tmp_path)

    assert NAME in str(excinfo.value)
    assert URL in str(excinfo.value)
    assert isinstance(excinfo.value.__cause__, ValueError)
    assert str(excinfo.value.__cause__) in str(excinfo.value)
    assert not (tmp_path / "sub" / "x.txt.gz").exists()
    assert downloads.urls == [URL]


def test_fetch_reports_download_os_error(tmp_path, monkeypatch):
    error = OSError("synthetic connection failure")
    downloads = serve_downloads(monkeypatch, error)

    with pytest.raises(ResourceError) as excinfo:
        _provider.fetch(synthetic_resource(), tmp_path)

    message = str(excinfo.value)
    assert message == (
        f"Cannot fetch {NAME} from {URL} (synthetic connection failure); check the "
        f"network connection and that {tmp_path} can be written to, or place a copy "
        f"of the file matching {sha256(SERVED)} at {tmp_path / NAME}"
    )
    assert excinfo.value.__cause__ is error
    assert not (tmp_path / "sub" / "x.txt.gz").exists()
    assert downloads.urls == [URL]


def expected_files():
    """Every downloaded file's cache name and URL, derived from the naming rules.

    For example (one per assembly):
    fasta/NCBI36/Homo_sapiens.NCBI36.54.dna.chromosome.1.fa.gz <- https://ftp.ensembl.org/pub/release-54/fasta/homo_sapiens/dna/Homo_sapiens.NCBI36.54.dna.chromosome.1.fa.gz
    fasta/GRCh37/Homo_sapiens.GRCh37.dna.chromosome.MT.fa.gz <- https://ftp.ensembl.org/pub/grch37/release-96/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.dna.chromosome.MT.fa.gz
    fasta/GRCh38/Homo_sapiens.GRCh38.dna.chromosome.X.fa.gz <- https://ftp.ensembl.org/pub/release-96/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.X.fa.gz
    """
    expected = dict(TABLES)
    for assembly, (directory, release) in FASTA_RELEASES.items():
        for chrom in CHROMOSOMES:
            file = f"Homo_sapiens.{assembly}.{release}dna.chromosome.{chrom}.fa.gz"
            expected[f"fasta/{assembly}/{file}"] = (
                f"https://ftp.ensembl.org/pub/{directory}/fasta/homo_sapiens/dna/{file}"
            )
    return expected


def test_file_table():
    names = [resource.name for resource in FILES]

    # 5 tables + 3 assemblies x 25 chromosomes (1-22, X, Y, MT) = 80 files.
    assert len(FILES) == 80
    assert len(set(names)) == 80
    assert all(isinstance(resource, Resource) for resource in FILES)
    assert all(resource.url.startswith("https://") for resource in FILES)
    assert all(
        re.fullmatch(r"sha256:[0-9a-f]{64}", resource.known_hash) for resource in FILES
    )
    assert {resource.name: resource.url for resource in FILES} == expected_files()


@pytest.mark.parametrize(
    "method, name",
    [
        ("get_chip_clusters", "chip_clusters.tsv.gz"),
        ("get_low_quality_snps", "low_quality_snps.tsv.gz"),
        ("get_dbsnp_151_37_reverse", "dbsnp_151_37_reverse.txt.gz"),
        ("get_gsa_rsid", "gsa_rsid_map.txt.gz"),
        ("get_gsa_chrpos", "gsa_chrpos_map.txt.gz"),
    ],
)
def test_table_download_failure_names_file_and_url(tmp_path, monkeypatch, method, name):
    url = TABLES[name]
    downloads = serve_downloads(monkeypatch, OSError("synthetic connection failure"))

    with pytest.raises(ResourceError) as excinfo:
        getattr(Resources(cache_dir=tmp_path), method)()

    assert name in str(excinfo.value)
    assert url in str(excinfo.value)
    assert downloads.urls == [url]


def test_reference_sequence_download_failure_names_file_and_url(tmp_path, monkeypatch):
    url = GRCH37_MT_URL
    file = url.rsplit("/", 1)[1]
    downloads = serve_downloads(monkeypatch, OSError("synthetic connection failure"))

    with pytest.raises(ResourceError) as excinfo:
        Resources(cache_dir=tmp_path).get_reference_sequences("GRCh37", ["MT"])

    assert file in str(excinfo.value)
    assert url in str(excinfo.value)
    assert downloads.urls == [url]


def test_cached_assembly_map_loads_without_requests(tmp_path, monkeypatch):
    serve_downloads(monkeypatch)
    transport = serve_rest(monkeypatch)
    chromosomes = cached_chromosomes()
    (tmp_path / ARCHIVE).write_bytes(archive_bytes(complete_members(chromosomes)))

    result = Resources(cache_dir=tmp_path).get_assembly_mapping_data("NCBI36", "GRCh37")

    # Member "<chrom>.json" becomes key "<chrom>", mapped to the parsed JSON object.
    assert dict(result) == {
        chrom: chromosomes.get(chrom, {"mappings": []}) for chrom in CHROMOSOMES
    }
    # Blocks keep their archive order (the first block starts after the second).
    assert [block["original"]["start"] for block in result["1"]["mappings"]] == [
        1001,
        1,
        31551463,
    ]
    assert result["X"]["mappings"][0]["mapped"] == {
        "seq_region_name": "X",
        "strand": 1,
        "start": 701,
        "end": 800,
        "assembly": "GRCh37",
    }
    assert transport.urls == []


@pytest.mark.parametrize(
    "data",
    [
        pytest.param(
            archive_with_bad_chromosome(("mappings", 0, "mapped", "strand"), 0),
            id="strand-0",
        ),
        pytest.param(
            archive_with_bad_chromosome(("mappings", 0, "mapped", "strand"), True),
            id="strand-bool",
        ),
        pytest.param(
            archive_with_bad_chromosome(("mappings", 0, "original", "start"), "100"),
            id="start-string",
        ),
        pytest.param(
            archive_with_bad_chromosome(("mappings", 0, "original", "end"), MISSING),
            id="end-missing",
        ),
        pytest.param(
            archive_with_bad_chromosome(("mappings", 0, "original", "start"), 0),
            id="start-0",
        ),
        pytest.param(
            archive_with_bad_chromosome(("mappings", 0, "mapped", "end"), 2**32),
            id="end-above-uint32",
        ),
        pytest.param(
            archive_bytes(complete_members({"2": cached_chromosomes()["1"]})),
            id="other-chromosome-blocks",
        ),
        pytest.param(
            archive_with_bad_chromosome(
                ("mappings", 0, "mapped", "seq_region_name"), 1
            ),
            id="seq-region-name-int",
        ),
        pytest.param(
            archive_with_bad_chromosome(("mappings", 0, "mapped"), MISSING),
            id="mapped-missing",
        ),
        pytest.param(
            archive_with_bad_chromosome(("mappings",), EXAMPLE_BLOCK),
            id="mappings-not-a-list",
        ),
        pytest.param(
            archive_bytes(
                {**complete_members(cached_chromosomes()), "2.json": b'{"mappings": ['}
            ),
            id="member-not-json",
        ),
        pytest.param(
            archive_bytes(complete_members({**cached_chromosomes(), "2": []})),
            id="chromosome-a-list",
        ),
        pytest.param(
            archive_bytes(complete_members({"2": {"mappings": [1]}})),
            id="block-not-an-object",
        ),
        pytest.param(
            archive_bytes({**complete_members({}), "2.json": b"[" * 200_000}),
            id="member-nested-too-deeply",
        ),
        pytest.param(b"not a gzip-compressed tar archive\n", id="not-an-archive"),
        pytest.param(b"", id="empty-file"),
        pytest.param(gzip.compress(b"text"), id="gzip-not-a-tar"),
        pytest.param(
            corrupted_deflate(archive_bytes(complete_members(cached_chromosomes()))),
            id="deflate-corrupted",
        ),
        pytest.param(
            altered_crc(archive_bytes(complete_members(cached_chromosomes()))),
            id="gzip-crc-altered",
        ),
        pytest.param(
            archive_bytes(complete_members(cached_chromosomes()))[:-8],
            id="gzip-trailer-cut",
        ),
        pytest.param(
            archive_bytes(complete_members_except("MT.json")),
            id="chromosome-missing",
        ),
        pytest.param(
            archive_bytes(
                [
                    *complete_members({}).items(),
                    ("1.json.bak", json_bytes({"mappings": []})),
                ]
            ),
            id="unexpected-name",
        ),
        pytest.param(
            archive_bytes(
                [
                    *complete_members({}).items(),
                    ("1.json", json_bytes({"mappings": []})),
                ]
            ),
            id="duplicate-name",
        ),
        pytest.param(
            archive_bytes(
                [
                    *complete_members_except("MT.json"),
                    ("MT.json", link_to("1.json", tarfile.SYMTYPE)),
                ]
            ),
            id="symbolic-link",
        ),
        pytest.param(
            archive_bytes(
                [
                    *complete_members_except("MT.json"),
                    ("MT.json", link_to("1.json", tarfile.LNKTYPE)),
                ]
            ),
            id="hard-link",
        ),
        pytest.param(
            archive_bytes(
                [*complete_members_except("MT.json"), ("MT.json", oversized_member())]
            ),
            id="member-size-overflows",
        ),
    ],
)
def test_bad_cached_archive_is_built_again(tmp_path, monkeypatch, data):
    serve_downloads(monkeypatch)
    error = OSError("synthetic connection failure")
    transport = serve_rest(monkeypatch, error)
    (tmp_path / ARCHIVE).write_bytes(data)

    with pytest.raises(ResourceError) as excinfo:
        Resources(cache_dir=tmp_path).get_assembly_mapping_data("NCBI36", "GRCh37")

    # The cached archive was rejected, so building the map made its first request.
    assert str(excinfo.value) == f"GET {CHROMOSOME_1_URL} failed"
    assert excinfo.value.__cause__ is error
    assert transport.urls == [CHROMOSOME_1_URL]
    assert files_in(tmp_path) == {tmp_path / ARCHIVE}


def test_bad_cached_archive_is_replaced_by_the_built_one(tmp_path, monkeypatch, caplog):
    serve_downloads(monkeypatch)
    served = rest_chromosomes()
    transport = serve_rest(monkeypatch, *map(json_bytes, served.values()))
    archive = tmp_path / ARCHIVE
    archive.write_bytes(archive_with_bad_chromosome(("mappings", 0, "mapped"), MISSING))

    with caplog.at_level(logging.WARNING, logger=_provider.__name__):
        result = Resources(cache_dir=tmp_path).get_assembly_mapping_data(
            "NCBI36", "GRCh37"
        )

    assert caplog.messages == [
        f"Cannot read assembly mapping data from {archive}; downloading it again"
    ]
    assert len(transport.urls) == 25
    assert dict(result) == served
    assert files_in(tmp_path) == {archive}
    assert_archive_cached(tmp_path, monkeypatch, served)


def test_assembly_map_downloads_from_rest_and_caches_archive(tmp_path, monkeypatch):
    serve_downloads(monkeypatch)
    served = rest_chromosomes()
    served["1"]["mappings"].append(copy.deepcopy(INVERTED_BLOCK))
    transport = serve_rest(
        monkeypatch, *(json_bytes(served[chrom]) for chrom in CHROMOSOMES)
    )

    result = Resources(cache_dir=tmp_path).get_assembly_mapping_data("NCBI36", "GRCh37")

    assert transport.urls == [
        f"https://rest.ensembl.org/map/human/NCBI36/{chrom}/GRCh37?"
        for chrom in CHROMOSOMES
    ]
    assert dict(result) == served
    assert_archive_cached(tmp_path, monkeypatch, served)


def strand_0(chromosome):
    """``chromosome`` with strand 0, which is neither -1 nor 1, in its first block."""
    chromosome["mappings"][0]["mapped"]["strand"] = 0
    return chromosome


@pytest.mark.parametrize(
    "chromosome_2",
    [
        pytest.param(strand_0(rest_chromosome(1, "2")), id="strand-0"),
        pytest.param(rest_chromosome(1, "3"), id="other-chromosome"),
    ],
)
def test_malformed_rest_response_leaves_no_files(tmp_path, monkeypatch, chromosome_2):
    serve_downloads(monkeypatch)
    bodies = [
        json_bytes(rest_chromosome(index, chrom))
        for index, chrom in enumerate(CHROMOSOMES)
    ]
    # Chromosome 2 is the second request.
    bodies[1] = json_bytes(chromosome_2)
    serve_rest(monkeypatch, *bodies)

    with pytest.raises(ResourceError):
        Resources(cache_dir=tmp_path).get_assembly_mapping_data("NCBI36", "GRCh37")

    assert not (tmp_path / ARCHIVE).exists()
    assert files_in(tmp_path) == set()


def test_unwritable_cache_directory_is_reported(tmp_path, monkeypatch):
    serve_downloads(monkeypatch)
    transport = serve_rest(monkeypatch)
    cache_dir = tmp_path / "cache"
    cache_dir.write_bytes(b"a file where the cache directory should be\n")

    with pytest.raises(ResourceError) as excinfo:
        Resources(cache_dir=cache_dir).get_assembly_mapping_data("NCBI36", "GRCh37")

    assert str(cache_dir / ARCHIVE) in str(excinfo.value)
    assert "can be written to" in str(excinfo.value)
    assert isinstance(excinfo.value.__cause__, OSError)
    assert transport.urls == []


def test_failure_to_publish_archive_is_reported_and_cleaned_up(tmp_path, monkeypatch):
    serve_downloads(monkeypatch)
    serve_rest(
        monkeypatch,
        *(
            json_bytes(rest_chromosome(index, chrom))
            for index, chrom in enumerate(CHROMOSOMES)
        ),
    )
    error = PermissionError("synthetic rename failure")

    def fail_replace(self, target):
        raise error

    monkeypatch.setattr(Path, "replace", fail_replace)

    with pytest.raises(ResourceError) as excinfo:
        Resources(cache_dir=tmp_path).get_assembly_mapping_data("NCBI36", "GRCh37")

    assert str(tmp_path / ARCHIVE) in str(excinfo.value)
    assert excinfo.value.__cause__ is error
    assert files_in(tmp_path) == set()


def test_failed_cleanup_does_not_hide_download_error(tmp_path, monkeypatch):
    serve_downloads(monkeypatch)
    error = OSError("synthetic connection failure")
    serve_rest(monkeypatch, json_bytes(rest_chromosome(0, "1")), error)
    removals = []

    def fail_unlink(self, missing_ok=False):
        removals.append(self)
        raise PermissionError("synthetic removal failure")

    with monkeypatch.context() as patch:
        patch.setattr(Path, "unlink", fail_unlink)
        with pytest.raises(ResourceError) as excinfo:
            Resources(cache_dir=tmp_path).get_assembly_mapping_data("NCBI36", "GRCh37")

    assert str(excinfo.value) == (
        "GET https://rest.ensembl.org/map/human/NCBI36/2/GRCh37? failed"
    )
    assert excinfo.value.__cause__ is error
    # The temporary archive could not be removed, but no archive was published.
    assert [path.parent for path in removals] == [tmp_path]
    assert not (tmp_path / ARCHIVE).exists()


def test_default_provider_is_created_once(tmp_path, monkeypatch):
    serve_downloads(monkeypatch)
    monkeypatch.setattr(_provider, "_default", None)
    monkeypatch.setenv("SNPS_DATA_DIR", str(tmp_path))

    provider = _provider.default_provider()

    assert isinstance(provider, Resources)
    assert _provider._default is provider
    assert _provider.default_provider() is provider


def test_default_provider_is_created_once_across_threads(monkeypatch):
    workers = 8
    barrier = threading.Barrier(workers)
    created = []

    def create_provider():
        time.sleep(0.05)
        provider = object()
        created.append(provider)
        return provider

    monkeypatch.setattr(_provider, "_default", None)
    monkeypatch.setattr(_provider, "Resources", create_provider)
    results = [None] * workers

    def run(index):
        barrier.wait()
        results[index] = _provider.default_provider()

    threads = [threading.Thread(target=run, args=(index,)) for index in range(workers)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()

    [provider] = created
    assert all(result is provider for result in results)


CLUSTERS_TSV = b"1:101\tc1\n1:102\tc1, c3\n"


def warmed_provider(tmp_path, monkeypatch, cls=Resources):
    """A ``cls`` provider with its chip clusters table loaded, and the downloads."""
    data = gzip.compress(CLUSTERS_TSV)
    monkeypatch.setattr(
        _provider,
        "CHIP_CLUSTERS",
        dataclasses.replace(CHIP_CLUSTERS, known_hash=sha256(data)),
    )
    downloads = serve_downloads(monkeypatch, data)
    provider = cls(cache_dir=tmp_path)
    provider.get_chip_clusters()
    return provider, downloads


COPY_PROVIDER = {
    "shallow-copy": copy.copy,
    "deep-copy": copy.deepcopy,
    "pickle": lambda provider: pickle.loads(pickle.dumps(provider)),
}
copy_provider_param = pytest.mark.parametrize(
    "copy_provider", COPY_PROVIDER.values(), ids=list(COPY_PROVIDER)
)


@copy_provider_param
def test_copies_reload_tables_from_the_cache(tmp_path, monkeypatch, copy_provider):
    provider, downloads = warmed_provider(tmp_path, monkeypatch)
    clusters = provider.get_chip_clusters()
    expected = clusters.copy()

    copied = copy_provider(provider)

    assert copied._tables == {}
    copied_clusters = copied.get_chip_clusters()
    pd.testing.assert_frame_equal(copied_clusters, expected)
    copied_clusters.loc[0, "pos"] = 999
    assert provider.get_chip_clusters() is clusters
    pd.testing.assert_frame_equal(clusters, expected)
    assert len(downloads.calls) == 1


class SlottedResources(Resources):
    __slots__ = ("extra",)


@copy_provider_param
def test_copies_keep_subclass_slots(tmp_path, monkeypatch, copy_provider):
    provider, _ = warmed_provider(tmp_path, monkeypatch, SlottedResources)
    provider.extra = "kept"

    copied = copy_provider(provider)

    assert copied.extra == "kept"
    assert copied._tables == {}
    assert provider._tables != {}


def test_pickled_vcf_task_holds_no_tables(tmp_path, monkeypatch):
    provider, _ = warmed_provider(tmp_path, monkeypatch)
    options = Options(
        alt_unavailable=".",
        chrom_prefix="",
        qc_only=False,
        qc_filter=False,
        source="",
        sex="",
    )
    task = _Task(pd.DataFrame(), "1", "GRCh37", provider, pd.Index([]), options)

    restored = pickle.loads(pickle.dumps(task))

    assert provider._tables != {}
    assert restored.resources._tables == {}


def test_table_with_wrong_hash_is_downloaded_again(tmp_path, monkeypatch):
    data = gzip.compress(CLUSTERS_TSV)
    resource = dataclasses.replace(CHIP_CLUSTERS, known_hash=sha256(data))
    monkeypatch.setattr(_provider, "CHIP_CLUSTERS", resource)
    cached = tmp_path / resource.name
    # A readable table, so that loading it would succeed.
    cached.write_bytes(gzip.compress(b"1:999\tstale\n"))
    error = OSError("synthetic connection failure")
    downloads = serve_downloads(monkeypatch, error, data)
    provider = Resources(cache_dir=tmp_path)

    with pytest.raises(ResourceError) as excinfo:
        provider.get_chip_clusters()

    assert excinfo.value.__cause__ is error
    assert downloads.urls == [resource.url]
    assert provider._tables == {}

    clusters = provider.get_chip_clusters()

    assert clusters["clusters"].tolist() == ["c1", "c1, c3"]
    assert sha256(cached.read_bytes()) == resource.known_hash
    assert downloads.urls == [resource.url, resource.url]


def test_missing_file_at_load_is_a_resource_error(tmp_path, monkeypatch):
    data = gzip.compress(CLUSTERS_TSV)
    resource = dataclasses.replace(CHIP_CLUSTERS, known_hash=sha256(data))
    monkeypatch.setattr(_provider, "CHIP_CLUSTERS", resource)
    serve_downloads(monkeypatch, data)
    fetch = _provider.fetch

    def fetch_then_remove(resource, cache_dir):
        path = fetch(resource, cache_dir)
        path.unlink()
        return path

    monkeypatch.setattr(_provider, "fetch", fetch_then_remove)

    with pytest.raises(ResourceError) as excinfo:
        Resources(cache_dir=tmp_path).get_chip_clusters()

    assert str(excinfo.value).startswith(
        f"Cannot load {resource.name} from {tmp_path / resource.name}"
    )
    assert isinstance(excinfo.value.__cause__, FileNotFoundError)
