# Adapted from puretabix/bgzip.py of puretabix 5.4.0, commit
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
"""Block-gzip (BGZF) compression.

References
----------
1. The SAM/BAM Format Specification Working Group (2025), Sequence Alignment/Map
   Format Specification, section 4.1.
   https://samtools.github.io/hts-specs/SAMv1.pdf
"""

from __future__ import annotations

import struct
import zlib

import numpy as np
import numpy.typing as npt

# input bytes per block, so that even incompressible input fits a 64 KiB block
_BLOCK_INPUT = 0xFF00
# ID1, ID2, CM, FLG, MTIME, XFL, OS, XLEN, SI1, SI2, SLEN, BSIZE
_HEADER = struct.Struct("<BBBBIBBHBBHH")
# CRC32, ISIZE
_TRAILER = struct.Struct("<II")
_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def compress(
    data: bytes, offsets: npt.ArrayLike = ()
) -> tuple[bytes, npt.NDArray[np.uint64]]:
    """Compress data as BGZF blocks followed by the end-of-file block.

    Parameters
    ----------
    data : bytes
        data to compress
    offsets : array_like of int
        offsets into ``data``, each from 0 to ``len(data)``

    Returns
    -------
    bytes
        the BGZF data
    numpy.ndarray of uint64
        one virtual offset per input offset, in the same order; as in htslib, an
        offset at a block boundary is the start of the next block, so ``len(data)`` is
        the start of the end-of-file block
    """
    view = memoryview(data)
    firsts = range(0, len(data), _BLOCK_INPUT)
    blocks = [_block(view[first : first + _BLOCK_INPUT]) for first in firsts]
    # compressed and uncompressed starts of the data blocks and the end-of-file block
    block_offsets = np.cumsum([0, *map(len, blocks)], dtype=np.uint64)
    block_firsts = np.array([*firsts, len(data)], dtype=np.uint64)
    uncompressed = np.asarray(offsets, dtype=np.uint64)
    block = np.searchsorted(block_firsts, uncompressed, side="right") - 1
    virtual = np.left_shift(block_offsets[block], 16) | (
        uncompressed - block_firsts[block]
    )
    return b"".join([*blocks, _EOF]), virtual


def _block(chunk: memoryview) -> bytes:
    """Return one BGZF block holding ``chunk``."""
    deflated = zlib.compress(chunk, wbits=-15)
    size = _HEADER.size + len(deflated) + _TRAILER.size
    header = _HEADER.pack(31, 139, 8, 4, 0, 0, 255, 6, ord("B"), ord("C"), 2, size - 1)
    return header + deflated + _TRAILER.pack(zlib.crc32(chunk), len(chunk))
