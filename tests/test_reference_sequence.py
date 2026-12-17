"""Tests for ReferenceSequence (lazy FASTA loading) and reference sequence arguments."""

import dataclasses
import hashlib
from pathlib import Path

import numpy as np
import pytest

from snps.exceptions import ResourceError
from snps.resources import ReferenceSequence, Resources, _provider, _reference
from snps.resources._table import REFERENCE_SEQUENCES
from tests.support.files import sha256, write_fasta
from tests.support.network import serve_downloads

HEADER = b">MT dna:chromosome chromosome:GRCh37:MT:101:120:1 REF"
LINES = [b"GATCACAG", b"GTCTATCA", b"CCCT"]
BASES = b"GATCACAGGTCTATCACCCT"
URL = "https://example.invalid/Homo_sapiens.GRCh37.dna.chromosome.MT.fa.gz"


def write_mt_fasta(path, newline=b"\n", final_newline=True):
    return write_fasta(path, HEADER, LINES, newline, final_newline)


def mt_sequence(path, assembly="GRCh37"):
    return ReferenceSequence(
        ID="MT",
        url=URL,
        path=str(path),
        assembly=assembly,
        species="Homo sapiens",
        taxonomy="x",
    )


@pytest.mark.parametrize(
    "assembly, build", [("GRCh37", "B37"), ("GRCh38", "B38"), ("NCBI36", "B36")]
)
def test_reference_sequence_metadata(tmp_path, assembly, build):
    path = write_mt_fasta(tmp_path / "MT.fa.gz")

    seq = mt_sequence(path, assembly)

    assert seq.ID == "MT"
    assert seq.chrom == "MT"
    assert seq.url == URL
    assert seq.path == str(path)
    assert seq.assembly == assembly
    assert seq.build == build
    assert seq.species == "Homo sapiens"
    assert seq.taxonomy == "x"


@pytest.mark.parametrize("newline", [b"\n", b"\r\n"], ids=["LF", "CRLF"])
@pytest.mark.parametrize(
    "final_newline", [True, False], ids=["final-break", "no-final-break"]
)
def test_reference_sequence_loads_fasta(tmp_path, newline, final_newline):
    path = write_mt_fasta(tmp_path / "MT.fa.gz", newline, final_newline)

    sequence = mt_sequence(path).sequence

    assert sequence.dtype == np.uint8
    assert sequence.shape == (20,)
    assert sequence.tobytes() == BASES
    assert sequence.flags.writeable
    # Each of these loads the file on first access, so read each from a fresh object.
    assert {
        name: getattr(mt_sequence(path), name)
        for name in ("md5", "start", "end", "length")
    } == {
        "md5": hashlib.md5(BASES).hexdigest(),
        "start": 101,
        "end": 120,
        "length": 20,
    }


@pytest.mark.parametrize("newline", [b"\n", b"\r\n"], ids=["LF", "CRLF"])
def test_reference_sequence_loads_same_in_small_chunks(tmp_path, monkeypatch, newline):
    path = write_mt_fasta(tmp_path / "MT.fa.gz", newline)
    # Three-byte chunks split the first CRLF across two reads.
    monkeypatch.setattr(_reference, "_CHUNK_SIZE", 3)

    seq = mt_sequence(path)

    assert (seq.sequence.tobytes(), seq.md5) == (BASES, hashlib.md5(BASES).hexdigest())


def test_clear_reloads_same_values(tmp_path):
    seq = mt_sequence(write_mt_fasta(tmp_path / "MT.fa.gz"))
    assert seq.sequence.tobytes() == BASES
    assert (seq.md5, seq.start, seq.end, seq.length) == (
        hashlib.md5(BASES).hexdigest(),
        101,
        120,
        20,
    )
    # Clearing the sequence must discard in-memory changes.
    seq.sequence[0] = ord("N")

    seq.clear()

    assert (seq.start, seq.end, seq.length, seq.md5) == (
        101,
        120,
        20,
        hashlib.md5(BASES).hexdigest(),
    )
    assert seq.sequence.dtype == np.uint8
    assert seq.sequence.tobytes() == BASES


@pytest.mark.parametrize(
    "assembly, chroms",
    [
        pytest.param("hg19", ["MT"], id="assembly-hg19"),
        pytest.param("37", ["MT"], id="assembly-37"),
        # MT is valid, so PAR must be rejected before MT is downloaded.
        pytest.param("GRCh37", ["MT", "PAR"], id="chrom-PAR"),
    ],
)
def test_get_reference_sequences_rejects_unknown_arguments(
    tmp_path, monkeypatch, assembly, chroms
):
    downloads = serve_downloads(monkeypatch)

    with pytest.raises(ValueError):
        Resources(cache_dir=tmp_path).get_reference_sequences(assembly, chroms)

    assert downloads.urls == []


def record_hash(monkeypatch, chrom, data, assembly="GRCh37"):
    """Make ``chrom`` of ``assembly`` expect ``data``; return its resource."""
    resource = dataclasses.replace(
        REFERENCE_SEQUENCES[assembly][chrom],
        known_hash=sha256(data),
    )
    monkeypatch.setitem(REFERENCE_SEQUENCES[assembly], chrom, resource)
    return resource


def test_reference_sequence_file_is_checked_on_every_call(tmp_path, monkeypatch):
    data = write_mt_fasta(tmp_path / "served.fa.gz").read_bytes()
    resource = record_hash(monkeypatch, "MT", data)
    error = OSError("synthetic connection failure")
    downloads = serve_downloads(monkeypatch, data, error)
    resources = Resources(cache_dir=tmp_path / "cache")

    [sequence] = resources.get_reference_sequences("GRCh37", ["MT"]).values()
    assert sequence.sequence.tobytes() == BASES
    (tmp_path / "cache" / resource.name).write_bytes(b"corrupted bytes\n")

    # The bad file is not used, and the download that would replace it fails.
    with pytest.raises(ResourceError) as excinfo:
        resources.get_reference_sequences("GRCh37", ["MT"])

    assert excinfo.value.__cause__ is error
    assert downloads.urls == [resource.url, resource.url]


def test_get_reference_sequences_returns_requested_chromosomes(tmp_path, monkeypatch):
    data = write_mt_fasta(tmp_path / "served.fa.gz").read_bytes()
    record_hash(monkeypatch, "1", data)
    record_hash(monkeypatch, "2", data)
    downloads = serve_downloads(monkeypatch, data, data)
    resources = Resources(cache_dir=tmp_path / "cache")

    both = resources.get_reference_sequences("GRCh37", ["1", "2"])
    second = resources.get_reference_sequences("GRCh37", ["2"])
    neither = resources.get_reference_sequences("GRCh37", [])

    assert [(chrom, sequence.ID) for chrom, sequence in both.items()] == [
        ("1", "1"),
        ("2", "2"),
    ]
    assert [(chrom, sequence.ID) for chrom, sequence in second.items()] == [("2", "2")]
    assert neither == {}
    assert len(downloads.calls) == 2


def test_reference_sequence_loads_after_working_directory_changes(
    tmp_path, monkeypatch
):
    data = write_mt_fasta(tmp_path / "served.fa.gz").read_bytes()
    resource = record_hash(monkeypatch, "MT", data)
    serve_downloads(monkeypatch, data)
    (tmp_path / "elsewhere").mkdir()
    monkeypatch.chdir(tmp_path)

    [sequence] = (
        Resources(cache_dir="cache").get_reference_sequences("GRCh37", ["MT"]).values()
    )
    monkeypatch.chdir(tmp_path / "elsewhere")

    assert Path(sequence.path).is_absolute()
    assert Path(sequence.path).samefile(tmp_path / "cache" / resource.name)
    assert sequence.sequence.tobytes() == BASES


@pytest.mark.parametrize("chrom", ["12", "MT"])
def test_get_reference_sequences_takes_one_chromosome_as_string(
    tmp_path, monkeypatch, chrom
):
    data = write_mt_fasta(tmp_path / "served.fa.gz").read_bytes()
    resource = record_hash(monkeypatch, chrom, data)
    downloads = serve_downloads(monkeypatch, data)

    sequences = Resources(cache_dir=tmp_path / "cache").get_reference_sequences(
        "GRCh37", chrom
    )

    assert [(key, sequence.ID) for key, sequence in sequences.items()] == [
        (chrom, chrom)
    ]
    assert downloads.urls == [resource.url]


def test_get_reference_sequences_rejects_unknown_chromosome_string(
    tmp_path, monkeypatch
):
    downloads = serve_downloads(monkeypatch)

    with pytest.raises(ValueError, match="No reference sequence for chromosome '23'"):
        Resources(cache_dir=tmp_path).get_reference_sequences("GRCh37", "23")

    assert downloads.urls == []


def test_get_reference_sequences_takes_chromosomes_from_a_generator(
    tmp_path, monkeypatch
):
    data = write_mt_fasta(tmp_path / "served.fa.gz").read_bytes()
    record_hash(monkeypatch, "1", data)
    record_hash(monkeypatch, "2", data)
    serve_downloads(monkeypatch, data, data)

    sequences = Resources(cache_dir=tmp_path / "cache").get_reference_sequences(
        "GRCh37", (chrom for chrom in ["1", "2"])
    )

    assert list(sequences) == ["1", "2"]


def test_get_reference_sequences_fetches_repeated_chromosomes_once(
    tmp_path, monkeypatch
):
    data = write_mt_fasta(tmp_path / "served.fa.gz").read_bytes()
    record_hash(monkeypatch, "MT", data)
    fetched = []
    fetch = _provider.fetch

    def record_fetch(resource, cache_dir):
        fetched.append(resource.name)
        return fetch(resource, cache_dir)

    monkeypatch.setattr(_provider, "fetch", record_fetch)
    serve_downloads(monkeypatch, data)

    sequences = Resources(cache_dir=tmp_path / "cache").get_reference_sequences(
        "GRCh37", ["MT", "MT", "MT"]
    )

    assert list(sequences) == ["MT"]
    assert fetched == [REFERENCE_SEQUENCES["GRCh37"]["MT"].name]


def test_get_all_reference_sequences_reads_a_generator_once_for_all_assemblies(
    tmp_path, monkeypatch
):
    data = write_mt_fasta(tmp_path / "served.fa.gz").read_bytes()
    for assembly in REFERENCE_SEQUENCES:
        record_hash(monkeypatch, "MT", data, assembly)
    downloads = serve_downloads(monkeypatch, *[data] * len(REFERENCE_SEQUENCES))

    sequences = Resources(cache_dir=tmp_path / "cache").get_all_reference_sequences(
        chroms=(chrom for chrom in ["MT", "MT"])
    )

    assert {assembly: list(chroms) for assembly, chroms in sequences.items()} == {
        assembly: ["MT"] for assembly in REFERENCE_SEQUENCES
    }
    assert downloads.urls == [
        REFERENCE_SEQUENCES[assembly]["MT"].url for assembly in REFERENCE_SEQUENCES
    ]
