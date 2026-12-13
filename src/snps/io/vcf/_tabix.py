# Adapted from puretabix/tabix.py of puretabix 5.4.0, commit
# 3c7a2eacfb2abbbe3eb0c95707058230d5d2134d (https://github.com/sanogenetics/puretabix).
#
# MIT License
#
# Copyright (c) 2020 Adam Faulconbridge
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.
"""Tabix indexes of BGZF-compressed VCF.

References
----------
1. Li, The Tabix index file format.
   https://samtools.github.io/hts-specs/tabix.pdf
2. The SAM/BAM Format Specification Working Group (2025), Sequence Alignment/Map
   Format Specification, sections 5.1.3 and 5.2.
   https://samtools.github.io/hts-specs/SAMv1.pdf
"""

from __future__ import annotations

import itertools
import struct
from collections.abc import Sequence

import numpy as np
import numpy.typing as npt

# format (VCF), sequence name column, begin column, end column (none), comment
# character and number of lines to skip
_VCF_LAYOUT = (2, 1, 2, 0, ord("#"), 0)
# bins cover 0-based positions below 2**29
_MAX_END = 1 << 29
# the smallest bins and the linear index windows span 2**14 bases
_WINDOW_SHIFT = 14
# the metadata pseudo-bin, numbered after every real bin
_METADATA_BIN = 37450


def tabix_index(
    contigs: Sequence[str],
    begins: npt.NDArray[np.int64],
    ends: npt.NDArray[np.int64],
    starts: npt.NDArray[np.uint64],
    stops: npt.NDArray[np.uint64],
) -> bytes:
    """Return the tabix index of VCF records, uncompressed.

    Parameters
    ----------
    contigs : sequence of str
        chromosome of each record, in file order
    begins : numpy.ndarray of int64
        0-based first base of each record (POS - 1)
    ends : numpy.ndarray of int64
        0-based end of each record, exclusive (POS - 1 + length of REF)
    starts : numpy.ndarray of uint64
        virtual offset of the first byte of each record line
    stops : numpy.ndarray of uint64
        virtual offset of the byte after each record line's newline

    Returns
    -------
    bytes
        the index, to be BGZF compressed

    Raises
    ------
    ValueError
        if the records are not grouped by chromosome and sorted by position, or a
        record has POS below 1, no REF base, or a last base beyond 536,870,912
    """
    names = np.asarray(contigs, dtype=np.str_)
    new_contig = np.ones(len(names), dtype=np.bool_)
    new_contig[1:] = names[1:] != names[:-1]
    contig_firsts = np.flatnonzero(new_contig)
    _validate(names, contig_firsts, begins, ends)

    encoded_names = b"".join(
        name.encode() + b"\0" for name in names[contig_firsts].tolist()
    )
    header = struct.pack(
        "<4s8i", b"TBI\x01", len(contig_firsts), *_VCF_LAYOUT, len(encoded_names)
    )
    parts = [header, encoded_names]
    bins = _bins(begins, ends)
    bounds = [*contig_firsts.tolist(), len(names)]
    for first, stop in itertools.pairwise(bounds):
        contig = slice(first, stop)
        parts.append(_bin_index(bins[contig], starts[contig], stops[contig]))
        parts.append(_linear_index(ends[contig], starts[contig]))
    return b"".join(parts)


def _validate(
    names: npt.NDArray[np.str_],
    contig_firsts: npt.NDArray[np.intp],
    begins: npt.NDArray[np.int64],
    ends: npt.NDArray[np.int64],
) -> None:
    """Validate record coordinates and chromosome order, naming a failing record."""
    unsorted = np.zeros(len(names), dtype=np.bool_)
    unsorted[1:] = begins[1:] < begins[:-1]
    # Positions may restart at a new chromosome, but each chromosome must be one group.
    unsorted[contig_firsts] = True
    _, first_runs = np.unique(names[contig_firsts], return_index=True)
    unsorted[contig_firsts[first_runs]] = False
    for invalid, reason in (
        (begins < 0, "POS must be at least 1"),
        (ends <= begins, "REF must have at least one base"),
        (ends > _MAX_END, f"the last base must be at most {_MAX_END:,}"),
        (unsorted, "sites must be grouped by chromosome and sorted by position"),
    ):
        if invalid.any():
            first = int(np.argmax(invalid))
            raise ValueError(
                f"chromosome {names[first]} position {begins[first] + 1}: "
                f"{reason} to be indexed"
            )


def _bins(
    begins: npt.NDArray[np.int64], ends: npt.NDArray[np.int64]
) -> npt.NDArray[np.int64]:
    """Return the smallest tabix bin containing each record (reg2bin)."""
    lasts = ends - 1
    bins = np.zeros(len(begins), dtype=np.int64)
    # from the largest bins to the smallest, so the smallest that holds a record wins
    for shift in (26, 23, 20, 17, _WINDOW_SHIFT):
        first_bin = ((_MAX_END >> shift) - 1) // 7
        same = (begins >> shift) == (lasts >> shift)
        bins = np.where(same, first_bin + (begins >> shift), bins)
    return bins


def _bin_index(
    bins: npt.NDArray[np.int64],
    starts: npt.NDArray[np.uint64],
    stops: npt.NDArray[np.uint64],
) -> bytes:
    """Encode the bins of one contig's records with their chunks, then its metadata."""
    run_firsts = np.flatnonzero(np.diff(bins, prepend=-1))
    run_lasts = np.append(run_firsts[1:], len(bins)) - 1
    run_bins = bins[run_firsts]
    order = np.argsort(run_bins, kind="stable")
    numbers, counts = np.unique(run_bins, return_counts=True)
    chunks = np.column_stack((starts[run_firsts[order]], stops[run_lasts[order]]))
    # Each bin is one 64-bit word holding its number and chunk count (uint32 and
    # int32, little-endian), followed by two words for each of its chunks.
    heads = 2 * (np.cumsum(counts) - counts)
    words = np.insert(chunks.ravel(), heads, numbers | (counts << 32)).astype("<u8")
    # The metadata pseudo-bin holds two pairs: the virtual offsets of the first record
    # and after the last, then the record count and the count of unmapped records,
    # which VCF does not have.
    metadata = np.array(
        [_METADATA_BIN | (2 << 32), starts[0], stops[-1], len(bins), 0], dtype="<u8"
    )
    return struct.pack("<i", len(numbers) + 1) + words.tobytes() + metadata.tobytes()


def _linear_index(ends: npt.NDArray[np.int64], starts: npt.NDArray[np.uint64]) -> bytes:
    """Encode the linear index of one contig's records."""
    reaches = np.maximum.accumulate((ends - 1) >> _WINDOW_SHIFT)
    windows = np.arange(reaches[-1] + 1)
    # Each window gets the first record that overlaps it or, if none does, the next
    # record.
    offsets = starts[np.searchsorted(reaches, windows)]
    return struct.pack("<i", len(windows)) + offsets.astype("<u8").tobytes()
