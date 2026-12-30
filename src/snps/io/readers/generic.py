"""Generic CSV and TSV files, including headerless four-column genotype TSV."""

from __future__ import annotations

import re
from dataclasses import replace

from snps.constants import NORMALIZED_DTYPES
from snps.io.readers._common import _MAX_POSITION
from snps.io.readers._registry import Header, ParsedData, ParseInput, ReaderFormat
from snps.io.readers._table import TableLayout, parse_table, read_table

_HEADER = "^#*[ \t]*rsid[, \t]*chr"
_NO_HEADER = "^rs[0-9]*[, \t]{1}[1]"
_HEADERLESS_ROW = re.compile(
    r"(?:rs|i)[0-9]+\t(?:[1-9]|1[0-9]|2[0-2]|X|Y|MT)\t"
    r"([0-9]+)\t(?:[ACGTID]{1,2}|--)(?:\r?\n)?"
)
_MAX_POSITION_DIGITS = len(str(_MAX_POSITION))

_COMMA_LAYOUT = TableLayout(separator=",", comment=None)
_TSV_LAYOUT = replace(_COMMA_LAYOUT, separator="\t")

LAYOUTS = (
    _COMMA_LAYOUT,
    _TSV_LAYOUT,
    replace(
        _COMMA_LAYOUT,
        separator=None,
        usecols=(0, 1, 2, 3),
        dtypes={**NORMALIZED_DTYPES, "pos": str},
    ),
)


def _is_headerless_tsv(line: str) -> bool:
    match = _HEADERLESS_ROW.fullmatch(line)
    if match is None:
        return False
    position = match[1].lstrip("0")
    return 0 < len(position) <= _MAX_POSITION_DIGITS and int(position) <= _MAX_POSITION


def _skiprows_for_separator_fallbacks(line: str) -> int | None:
    if re.match(_HEADER, line):
        return 1
    if re.match(_NO_HEADER, line):
        return 0
    return None


def _detect(header: Header) -> bool:
    line = header.first_line
    return _skiprows_for_separator_fallbacks(line) is not None or _is_headerless_tsv(
        line
    )


def _parse(parse_input: ParseInput) -> ParsedData:
    skip = _skiprows_for_separator_fallbacks(parse_input.header.first_line)
    if skip is None:
        return parse_table(_TSV_LAYOUT, parse_input)
    layouts = [replace(layout, skiprows=skip) for layout in LAYOUTS]
    return ParsedData(read_table(parse_input.source, *layouts))


def _source(header: Header) -> str:
    return "unknown"


FORMAT = ReaderFormat(name="generic", detect=_detect, parse=_parse, source=_source)
