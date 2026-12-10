"""Helpers shared by the raw data file readers."""

from __future__ import annotations

from typing import IO

import numpy as np
import pandas as pd

from snps.build_constants import CHROM_SIZES
from snps.io.readers._registry import Header

_MAX_POSITION = np.iinfo(np.uint32).max


def read_header(f: IO[bytes]) -> Header:
    """Read any leading comments and the line after them, decoded as UTF-8.

    The comments are a ``[Header]`` section that starts on the first line, or a
    block of ``#`` lines that blank lines may precede.

    Parameters
    ----------
    f : file object
        binary file to read

    Returns
    -------
    Header
        start of the file, with its line endings kept
    """
    first_line = line = read_line(f)
    comments = ""
    if first_line.startswith("[Header]"):
        while line and not line.startswith("[Data]"):
            comments += line
            line = read_line(f)
    else:
        while line in ("\n", "\r\n"):
            line = read_line(f)
        while line.startswith("#"):
            comments += line
            line = read_line(f)
    return Header(first_line, comments, line)


def read_data(f: IO[bytes]) -> str:
    """Read the text of a binary file after its comments, decoded as UTF-8."""
    return read_header(f).line_after_comments + f.read().decode()


def detect_build_from_comments(comments: str) -> int | None:
    """Return a build named in the comments of a raw genotype file, or None."""
    comments = comments.lower()
    if "build 36" in comments:
        return 36
    elif "build 37" in comments:
        return 37
    elif "build 38" in comments:
        return 38
    # "b37", "b38", "hg19" and "hg38" are not checked: they give false positives
    elif "grch38" in comments:
        return 38
    elif "grch37" in comments:
        return 37
    # Check for chromosome 1 length in comments
    elif str(CHROM_SIZES[37]["1"]) in comments:
        return 37
    elif str(CHROM_SIZES[38]["1"]) in comments:
        return 38
    elif str(CHROM_SIZES[36]["1"]) in comments:
        return 36
    return None


def read_line(f: IO[bytes]) -> str:
    """Read a line from a binary file, decoding it from UTF-8."""
    line = f.readline()
    # https://stackoverflow.com/a/606199
    return line.decode("utf-8")


def parse_positions(positions: pd.Series[str | float]) -> pd.Series[int]:
    """Convert positions to unsigned 32-bit integers.

    A position is valid when ``pandas.to_numeric`` reads it as a whole number from 0
    to 4294967295.

    Parameters
    ----------
    positions : pandas.Series of str or numbers
        positions as read from a file; missing positions are NaN

    Returns
    -------
    pandas.Series of numpy.uint32
        the positions, with the index of ``positions``

    Raises
    ------
    ValueError
        if a position is missing or invalid
    """
    values = pd.to_numeric(positions, errors="coerce")
    numbers = values.to_numpy(dtype=np.float64, na_value=np.nan)
    valid = (numbers >= 0) & (numbers <= _MAX_POSITION) & (np.floor(numbers) == numbers)
    if not valid.all():
        first = int(np.argmin(valid))
        if positions.isna().iloc[first]:
            raise ValueError("position is missing")
        raise ValueError(
            f"position '{positions.iloc[first]}' is not a whole number "
            f"from 0 to {_MAX_POSITION}"
        )
    return values.astype(np.uint32)
