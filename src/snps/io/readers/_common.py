"""Helpers shared by the raw data file readers."""

from __future__ import annotations

from typing import IO

import numpy as np
import pandas as pd

from snps.build_constants import CHROM_SIZES

_MAX_POSITION = np.iinfo(np.uint32).max


def extract_comments(f: IO[bytes], include_data: bool = False) -> tuple[str, str, str]:
    """Read the first line, the leading comments and optionally the data of a file.

    Parameters
    ----------
    f : file object
        binary file to read, decoded as UTF-8
    include_data : bool
        also read the rest of the file

    Returns
    -------
    tuple of str
        first line, comments, and data (empty unless ``include_data``)
    """
    line = read_line(f)

    first_line = line
    comments = ""
    data = ""

    if first_line.startswith("#"):
        while line.startswith("#"):
            comments += line
            line = read_line(f)
        if include_data:
            while line:
                data += line
                line = read_line(f)

    elif first_line.startswith("[Header]"):
        while line and not line.startswith("[Data]"):
            comments += line
            line = read_line(f)
        # Ignore the [Data] row
        line = read_line(f)
        if include_data:
            while line:
                data += line
                line = read_line(f)
    if not data and include_data:
        data = f.read().decode()
    return first_line, comments, data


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
