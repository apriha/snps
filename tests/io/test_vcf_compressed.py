import gzip
import io
import os
import shutil
import struct
import subprocess
from pathlib import Path

import numpy as np
import pytest

from snps.io.vcf._bgzf import compress
from snps.io.vcf._compressed import write_compressed
from snps.io.vcf._tabix import tabix_index
from tests.support.inputs import vcf_bytes

BLOCK = 65280
EOF = bytes.fromhex(
    "1f 8b 08 04 00 00 00 00 00 ff 06 00 42 43 02 00 1b 00 03 00 00 00 00 00 00 00 00 00"
)
DATA = np.random.default_rng(0).bytes(2 * BLOCK + 10)
HEADER = vcf_bytes(
    metadata=(
        "##contig=<ID=1,length=1000000>",
        "##contig=<ID=2,length=1000>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    )
)
INVALID = [
    pytest.param(
        [("1", 1, "A"), ("2", 1, "A"), ("1", 2, "A")],
        "chromosome 1 position 2: sites must be grouped by chromosome and sorted",
        id="chromosome-reappears",
    ),
    pytest.param(
        [("1", 5, "A"), ("1", 4, "A")],
        "chromosome 1 position 4: sites must be grouped by chromosome and sorted",
        id="position-decreases",
    ),
    pytest.param(
        [("1", 0, "A")], "chromosome 1 position 0: POS must be at least 1", id="pos-0"
    ),
    pytest.param(
        [("1", 2**29, "AC")],
        "chromosome 1 position 536870912: the last base must be at most 536,870,912",
        id="beyond-last-base",
    ),
    pytest.param(
        [("1", 1, "")],
        "chromosome 1 position 1: REF must have at least one base",
        id="empty-ref",
    ),
]


def vcf_lines(records):
    """Return one record line for each (chromosome, POS, REF)."""
    return [
        f"{chrom}\t{pos}\trs{i}\t{ref}\t.\t.\t.\t.\tGT\t0/0\n".encode()
        for i, (chrom, pos, ref) in enumerate(records, start=1)
    ]


# (chromosome, POS, REF): windows 0, 0 and 1 of chromosome 1, window 0 of chromosome 2
SMALL = [("1", 100, "A"), ("1", 200, "C"), ("1", 20000, "G"), ("2", 5, "T")]
SMALL_BODY = b"".join(vcf_lines(SMALL))


def coordinates(records):
    """Return the chromosomes, positions and REF lengths of records."""
    return {
        "chroms": [chrom for chrom, _, _ in records],
        "positions": np.array([pos for _, pos, _ in records], dtype=np.uint32),
        "ref_lengths": [len(ref) for _, _, ref in records],
    }


def write_indexed(path, records, **kwargs):
    """Write records with an index and return their lines."""
    lines = vcf_lines(records)
    write_compressed(
        path, HEADER, b"".join(lines), index=True, **coordinates(records), **kwargs
    )
    return lines


def walk_blocks(data):
    """Return the compressed start and bytes of each BGZF block, found by its BSIZE."""
    blocks = []
    start = 0
    while start < len(data):
        (bsize,) = struct.unpack_from("<H", data, start + 16)
        blocks.append((start, data[start : start + bsize + 1]))
        start += bsize + 1
    return blocks


def parse_index(content):
    """Return each chromosome's bins and linear index.

    Bins map to pairs: chunks as (begin, end), except the metadata pseudo-bin's
    second pair, (record count, 0).
    """
    magic, n_ref, *layout, l_nm = struct.unpack_from("<4s8i", content)
    assert (magic, layout) == (b"TBI\x01", [2, 1, 2, 0, 35, 0])
    names = content[36 : 36 + l_nm].decode().split("\0")[:-1]
    assert len(names) == n_ref
    at = 36 + l_nm
    index = {}
    for name in names:
        bins = {}
        (n_bin,) = struct.unpack_from("<i", content, at)
        at += 4
        for _ in range(n_bin):
            number, n_chunk = struct.unpack_from("<Ii", content, at)
            offsets = struct.unpack_from(f"<{2 * n_chunk}Q", content, at + 8)
            bins[number] = list(zip(offsets[::2], offsets[1::2]))
            at += 8 + 16 * n_chunk
        (n_intv,) = struct.unpack_from("<i", content, at)
        linear = list(struct.unpack_from(f"<{n_intv}Q", content, at + 4))
        at += 4 + 8 * n_intv
        index[name] = (bins, linear)
    assert at == len(content)
    return index


def names_in(directory):
    """Return the sorted names of the files in a directory."""
    return sorted(path.name for path in directory.iterdir())


def test_compress_empty_data_is_the_eof_block():
    assert compress(b"")[0] == EOF


def test_compress_splits_data_into_blocks_of_65280_bytes():
    compressed, _ = compress(DATA)
    blocks = walk_blocks(compressed)
    assert len(blocks) == 4
    for _, block in blocks:
        # ID1, ID2, CM, FLG, MTIME, XFL, OS, XLEN, subfield identifier and SLEN
        fields = struct.unpack_from("<4BI2BH2sH", block)
        assert fields == (31, 139, 8, 4, 0, 0, 255, 6, b"BC", 2)
    sizes = [len(gzip.decompress(block)) for _, block in blocks]
    assert sizes == [BLOCK, BLOCK, 10, 0]
    assert compressed[-28:] == EOF
    assert gzip.decompress(compressed) == DATA


def test_compress_returns_virtual_offsets():
    # uncompressed offset: index of its block and offset within that block
    expected = {
        0: (0, 0),
        10: (0, 10),
        65279: (0, 65279),
        65280: (1, 0),
        65281: (1, 1),
        130560: (2, 0),
    }
    compressed, virtual = compress(DATA, list(expected))
    block_starts = [start for start, _ in walk_blocks(compressed)]
    assert virtual.dtype == np.uint64
    assert [(int(offset) >> 16, int(offset) & 0xFFFF) for offset in virtual] == [
        (block_starts[block], within) for block, within in expected.values()
    ]


@pytest.mark.parametrize("size", [0, 10, BLOCK])
def test_compress_addresses_the_end_of_data_in_the_eof_block(size):
    compressed, virtual = compress(b"x" * size, [size])
    assert virtual.tolist() == [(len(compressed) - len(EOF)) << 16]


def test_tabix_index_content():
    index = tabix_index(
        ["1", "1", "1", "1", "1", "1", "2"],
        np.array([0, 1, 16379, 16380, 16389, 49999, 39999], dtype=np.int64),
        np.array([1, 2, 16389, 16381, 16390, 50000, 40000], dtype=np.int64),
        np.array([100, 140, 180, 230, 270, 310, 350], dtype=np.uint64),
        np.array([140, 180, 230, 270, 310, 350, 390], dtype=np.uint64),
    )
    assert index == (
        struct.pack("<4s8i", b"TBI\x01", 2, 2, 1, 2, 0, 35, 0, 4)
        + b"1\x002\x00"
        # chromosome 1: 4 bins in ascending order and the metadata pseudo-bin
        # (offsets of its first record and after its last, then 6 and 0), then 4
        # linear index windows
        + struct.pack("<i", 5)
        + struct.pack("<Ii2Q", 585, 1, 180, 230)
        + struct.pack("<Ii4Q", 4681, 2, 100, 180, 230, 270)
        + struct.pack("<Ii2Q", 4682, 1, 270, 310)
        + struct.pack("<Ii2Q", 4684, 1, 310, 350)
        + struct.pack("<Ii4Q", 37450, 2, 100, 350, 6, 0)
        + struct.pack("<i4Q", 4, 100, 180, 310, 310)
        # chromosome 2
        + struct.pack("<i", 2)
        + struct.pack("<Ii2Q", 4683, 1, 350, 390)
        + struct.pack("<Ii4Q", 37450, 2, 350, 390, 1, 0)
        + struct.pack("<i3Q", 3, 350, 350, 350)
    )


def test_write_round_trips_through_gzip(tmp_path):
    path = tmp_path / "sample.vcf.gz"
    assert write_compressed(str(path), HEADER, SMALL_BODY) == path
    data = path.read_bytes()
    assert gzip.decompress(data) == HEADER + SMALL_BODY
    assert data.endswith(EOF)


def test_write_index_holds_record_line_offsets(tmp_path):
    path = tmp_path / "sample.vcf.gz"
    lines = write_indexed(path, SMALL)
    text = HEADER + b"".join(lines)
    # in block 0 a virtual offset equals the uncompressed offset; the end of the data
    # is the start of the end-of-file block
    assert len(text) < BLOCK
    starts = [text.index(line) for line in lines]
    stops = [start + len(line) for start, line in zip(starts, lines)]
    stops[-1] = (len(path.read_bytes()) - len(EOF)) << 16
    tbi = (tmp_path / "sample.vcf.gz.tbi").read_bytes()
    assert parse_index(gzip.decompress(tbi)) == {
        "1": (
            {
                4681: [(starts[0], stops[1])],
                4682: [(starts[2], stops[2])],
                37450: [(starts[0], stops[2]), (3, 0)],
            },
            [starts[0], starts[2]],
        ),
        "2": (
            {4681: [(starts[3], stops[3])], 37450: [(starts[3], stops[3]), (1, 0)]},
            [starts[3]],
        ),
    }


def test_write_index_of_no_records(tmp_path):
    path = tmp_path / "sample.vcf.gz"
    write_compressed(path, HEADER, b"", index=True)
    assert names_in(tmp_path) == ["sample.vcf.gz", "sample.vcf.gz.tbi"]
    assert gzip.decompress(path.read_bytes()) == HEADER
    tbi = (tmp_path / "sample.vcf.gz.tbi").read_bytes()
    assert parse_index(gzip.decompress(tbi)) == {}


def test_write_is_independent_of_file_name(tmp_path):
    write_indexed(tmp_path / "a.vcf.gz", SMALL)
    write_indexed(tmp_path / "b.vcf.gz", SMALL)
    for suffix in (".vcf.gz", ".vcf.gz.tbi"):
        a = (tmp_path / f"a{suffix}").read_bytes()
        assert a == (tmp_path / f"b{suffix}").read_bytes()


def test_write_index_accepts_a_last_base_of_536870912(tmp_path):
    write_indexed(tmp_path / "sample.vcf.gz", [("1", 2**29, "A")])
    assert names_in(tmp_path) == ["sample.vcf.gz", "sample.vcf.gz.tbi"]


@pytest.mark.parametrize(("records", "message"), INVALID)
def test_write_rejects_records_it_cannot_index(tmp_path, records, message):
    with pytest.raises(ValueError, match=message):
        write_indexed(tmp_path / "sample.vcf.gz", records)
    assert names_in(tmp_path) == []


@pytest.mark.parametrize("short", ["chroms", "positions", "ref_lengths"])
def test_write_rejects_mismatched_coordinate_counts(tmp_path, short):
    given = coordinates(SMALL)
    given[short] = given[short][:-1]
    with pytest.raises(ValueError, match="4 record lines"):
        write_compressed(
            tmp_path / "sample.vcf.gz", HEADER, SMALL_BODY, index=True, **given
        )
    assert names_in(tmp_path) == []


@pytest.mark.parametrize(
    ("name", "values"),
    [
        pytest.param("positions", [100.5, 200, 20000, 5], id="fractional-position"),
        pytest.param("ref_lengths", [True, True, True, True], id="boolean-lengths"),
        pytest.param("ref_lengths", [True, 1, 1, 1], id="boolean-among-lengths"),
        pytest.param("positions", [True, 200, 20000, 5], id="boolean-among-positions"),
        pytest.param(
            "positions",
            np.array([2**63, 200, 20000, 5], dtype=np.uint64),
            id="position-beyond-int64",
        ),
        pytest.param("positions", [2**31, 200, 20000, 5], id="position-beyond-int32"),
        pytest.param("ref_lengths", [[1], [1], [1], [1]], id="two-dimensional"),
    ],
)
def test_write_rejects_coordinates_that_are_not_32_bit_integers(tmp_path, name, values):
    given = coordinates(SMALL) | {name: values}
    with pytest.raises(ValueError, match=f"{name} must be 32-bit integers"):
        write_compressed(
            tmp_path / "sample.vcf.gz", HEADER, SMALL_BODY, index=True, **given
        )
    assert names_in(tmp_path) == []


def test_write_index_rejects_a_last_record_line_without_newline(tmp_path):
    with pytest.raises(ValueError, match="must end with a newline"):
        write_compressed(tmp_path / "sample.vcf.gz", HEADER, b"1\t100", index=True)
    assert names_in(tmp_path) == []


@pytest.mark.parametrize("atomic", [True, False])
@pytest.mark.parametrize(
    "existing",
    [
        "sample.vcf.gz",
        "sample.vcf.gz.csi",
        "sample.vcf.csi",
        "sample.vcf.gz.tbi",
        "sample.vcf.tbi",
        ".sample.vcf.gz.lock",
    ],
)
def test_write_index_refuses_an_existing_file(tmp_path, existing, atomic):
    (tmp_path / existing).write_bytes(b"existing")
    with pytest.raises(FileExistsError) as raised:
        write_indexed(tmp_path / "sample.vcf.gz", SMALL, atomic=atomic)
    assert raised.value.filename == str(tmp_path / existing)
    assert names_in(tmp_path) == [existing]
    assert (tmp_path / existing).read_bytes() == b"existing"


@pytest.mark.parametrize("atomic", [True, False])
@pytest.mark.parametrize(
    "existing",
    ["sample.vcf.gz.csi", "sample.vcf.csi", "sample.vcf.gz.tbi", "sample.vcf.tbi"],
)
def test_write_without_index_refuses_an_index_it_would_leave_stale(
    tmp_path, existing, atomic
):
    for name in ("sample.vcf.gz", existing):
        (tmp_path / name).write_bytes(b"existing")
    with pytest.raises(FileExistsError) as raised:
        write_compressed(tmp_path / "sample.vcf.gz", HEADER, SMALL_BODY, atomic=atomic)
    assert raised.value.filename == str(tmp_path / existing)
    assert names_in(tmp_path) == sorted(["sample.vcf.gz", existing])
    assert (tmp_path / "sample.vcf.gz").read_bytes() == b"existing"


def test_write_refuses_an_index_htslib_finds_for_a_dot_file(tmp_path):
    (tmp_path / ".csi").write_bytes(b"existing")
    with pytest.raises(FileExistsError) as raised:
        write_compressed(tmp_path / ".sample", HEADER, SMALL_BODY)
    assert raised.value.filename == str(tmp_path / ".csi")
    assert names_in(tmp_path) == [".csi"]


@pytest.mark.parametrize("other", ["sample.vcf.gz", "sample.vcf.gz.tbi"])
def test_write_index_keeps_a_file_another_program_creates_while_staging(
    tmp_path, monkeypatch, other
):
    fsync = os.fsync

    def fsync_as_another_program_writes(descriptor):
        (tmp_path / other).write_bytes(b"other")
        fsync(descriptor)

    monkeypatch.setattr(os, "fsync", fsync_as_another_program_writes)
    with pytest.raises(FileExistsError):
        write_indexed(tmp_path / "sample.vcf.gz", SMALL)
    assert names_in(tmp_path) == [other]
    assert (tmp_path / other).read_bytes() == b"other"


@pytest.mark.parametrize("atomic", [True, False])
@pytest.mark.parametrize("other", ["sample.vcf.gz", "sample.vcf.gz.tbi"])
def test_write_index_keeps_a_file_another_program_creates_after_the_check(
    tmp_path, monkeypatch, other, atomic
):
    (tmp_path / other).write_bytes(b"other")
    monkeypatch.setattr(os.path, "lexists", lambda path: False)
    with pytest.raises(FileExistsError):
        write_indexed(tmp_path / "sample.vcf.gz", SMALL, atomic=atomic)
    assert names_in(tmp_path) == [other]
    assert (tmp_path / other).read_bytes() == b"other"


@pytest.mark.parametrize("other_index", [True, False])
@pytest.mark.parametrize("index", [True, False])
def test_write_fails_while_another_call_writes_the_path(
    tmp_path, monkeypatch, index, other_index
):
    path = tmp_path / "sample.vcf.gz"
    fsync = os.fsync

    def fsync_while_another_call_writes(descriptor):
        with pytest.raises(FileExistsError) as raised:
            write_compressed(path, HEADER, b"", index=other_index)
        assert raised.value.filename == str(tmp_path / ".sample.vcf.gz.lock")
        fsync(descriptor)

    monkeypatch.setattr(os, "fsync", fsync_while_another_call_writes)
    write_compressed(path, HEADER, SMALL_BODY, index=index, **coordinates(SMALL))
    assert gzip.decompress(path.read_bytes()) == HEADER + SMALL_BODY
    assert names_in(tmp_path) == (
        ["sample.vcf.gz", "sample.vcf.gz.tbi"] if index else ["sample.vcf.gz"]
    )


class DiskFull(io.BufferedWriter):
    """A file whose writes fail."""

    def write(self, data):
        raise OSError("injected")


@pytest.mark.parametrize("atomic", [True, False])
def test_write_index_failure_removes_what_it_wrote(tmp_path, monkeypatch, atomic):
    unrelated = tmp_path / "notes.txt"
    unrelated.write_bytes(b"unrelated")
    path = tmp_path / "sample.vcf.gz"
    if atomic:
        rename = Path.replace

        def replace(self, target):
            if str(target).endswith(".tbi"):
                assert path.exists()
                raise OSError("injected")
            return rename(self, target)

        monkeypatch.setattr(Path, "replace", replace)
    else:
        open_file = Path.open

        def open_(self, mode="r", *args, **kwargs):
            if self.name.endswith(".tbi"):
                assert path.exists()
                return DiskFull(io.FileIO(self, mode))
            return open_file(self, mode, *args, **kwargs)

        monkeypatch.setattr(Path, "open", open_)
    with pytest.raises(OSError, match="injected"):
        write_indexed(path, SMALL, atomic=atomic)
    assert names_in(tmp_path) == ["notes.txt"]
    assert unrelated.read_bytes() == b"unrelated"


@pytest.mark.parametrize(("atomic", "left"), [(True, [b"existing"]), (False, [])])
def test_write_without_index_failure_removes_what_it_wrote(
    tmp_path, monkeypatch, atomic, left
):
    (tmp_path / "sample.vcf.gz").write_bytes(b"existing")
    with monkeypatch.context() as patch, pytest.raises(OSError, match="injected"):
        patch.setattr(Path, "open", lambda self, mode: DiskFull(io.FileIO(self, mode)))
        write_compressed(tmp_path / "sample.vcf.gz", HEADER, SMALL_BODY, atomic=atomic)
    assert [path.read_bytes() for path in tmp_path.iterdir()] == left


@pytest.mark.parametrize("atomic", [True, False])
def test_write_without_index_replaces_an_existing_file(tmp_path, atomic):
    path = tmp_path / "sample.vcf.gz"
    path.write_bytes(b"existing")
    write_compressed(path, HEADER, SMALL_BODY, atomic=atomic)
    assert gzip.decompress(path.read_bytes()) == HEADER + SMALL_BODY
    assert names_in(tmp_path) == ["sample.vcf.gz"]


@pytest.mark.parametrize("atomic", [True, False])
def test_write_needs_an_existing_directory(tmp_path, atomic):
    with pytest.raises(FileNotFoundError):
        write_indexed(tmp_path / "missing" / "sample.vcf.gz", SMALL, atomic=atomic)
    assert names_in(tmp_path) == []


def test_write_starts_at_current_buffer_position():
    buffer = io.BytesIO(b"existing")
    buffer.seek(3)
    assert write_compressed(buffer, HEADER, SMALL_BODY) is None
    assert not buffer.closed
    data = buffer.getvalue()
    assert data[:3] == b"exi"
    assert gzip.decompress(data[3:]) == HEADER + SMALL_BODY
    assert data.endswith(EOF)


def test_write_index_to_buffer_is_rejected():
    buffer = io.BytesIO()
    buffer.write(b"existing")
    with pytest.raises(ValueError, match="an index needs a file path"):
        write_indexed(buffer, SMALL)
    assert buffer.getvalue() == b"existing"
    assert buffer.tell() == len(b"existing")


def test_write_index_to_unicode_path(tmp_path):
    directory = tmp_path / "données"
    directory.mkdir()
    path = directory / "échantillon.vcf.gz"
    lines = write_indexed(path, SMALL)
    assert names_in(directory) == ["échantillon.vcf.gz", "échantillon.vcf.gz.tbi"]
    assert gzip.decompress(path.read_bytes()) == HEADER + b"".join(lines)


@pytest.mark.parametrize("atomic", [True, False])
def test_write_index_is_not_older_than_the_vcf(tmp_path, atomic):
    path = tmp_path / "sample.vcf.gz"
    write_indexed(path, SMALL, atomic=atomic)
    vcf_time = path.stat().st_mtime_ns
    assert (tmp_path / "sample.vcf.gz.tbi").stat().st_mtime_ns >= vcf_time


def large_records():
    """Return sorted records on chromosomes 1 and 2, one with a 10-base REF."""
    records = [("1", 1 + 50 * i, "ACGT"[i % 4]) for i in range(6000)]
    records.append(("1", 16380, "ACGTACGTAC"))
    records.sort(key=lambda record: record[1])
    return records + [("2", pos, "A") for pos in (100, 200, 300)]


LARGE = large_records()
LARGE_LINES = vcf_lines(LARGE)
LARGE_TEXT = [line.decode().rstrip("\n") for line in LARGE_LINES]
LINE_BOUNDS = np.cumsum([len(HEADER), *map(len, LARGE_LINES)])
# POS of the first record whose line starts in one block and ends in the next
CROSSING = next(
    pos
    for (_, pos, _), start, stop in zip(LARGE, LINE_BOUNDS, LINE_BOUNDS[1:])
    if start // BLOCK != (stop - 1) // BLOCK
)
needs_bcftools = pytest.mark.skipif(
    shutil.which("bcftools") is None, reason="bcftools is not installed"
)


@pytest.fixture(scope="module")
def large_vcf(tmp_path_factory):
    path = tmp_path_factory.mktemp("large") / "large.vcf.gz"
    write_indexed(path, LARGE)
    assert LINE_BOUNDS[-1] > 2 * BLOCK
    return path


def bcftools(*args):
    """Return the output lines of a bcftools command."""
    result = subprocess.run(
        ["bcftools", *args], check=True, capture_output=True, text=True
    )
    return result.stdout.splitlines()


@needs_bcftools
@pytest.mark.parametrize(
    ("region", "count"),
    [
        pytest.param("1:16386-16386", 1, id="inside-10-base-ref"),
        pytest.param(f"1:{CROSSING}-{CROSSING}", 1, id="line-across-blocks"),
        pytest.param(f"1:{CROSSING - 500}-{CROSSING + 500}", 21, id="around-blocks"),
        pytest.param("2", 3, id="chromosome-2"),
        pytest.param("1:2-50", 0, id="no-records"),
    ],
)
def test_bcftools_fetches_the_records_overlapping_a_region(large_vcf, region, count):
    chrom, _, span = region.partition(":")
    begin, end = map(int, span.split("-")) if span else (1, 2**29)
    expected = [
        text
        for (record_chrom, pos, ref), text in zip(LARGE, LARGE_TEXT)
        if record_chrom == chrom and pos <= end and pos + len(ref) - 1 >= begin
    ]
    assert len(expected) == count
    assert (
        bcftools("view", "-H", "--regions-overlap", "1", "-r", region, str(large_vcf))
        == expected
    )


@needs_bcftools
def test_bcftools_reads_every_record(large_vcf):
    assert bcftools("view", "-H", str(large_vcf)) == LARGE_TEXT


@needs_bcftools
def test_bcftools_reports_record_counts_per_chromosome(large_vcf):
    # chromosome, length from its ##contig line, records
    assert bcftools("index", "--stats", str(large_vcf)) == [
        "1\t1000000\t6001",
        "2\t1000\t3",
    ]
