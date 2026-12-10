"""Generic files from an unknown source that start with comments."""

from __future__ import annotations

import logging
import re
from dataclasses import replace

from snps.io.readers._registry import Header, ParsedData, ParseInput, ReaderFormat
from snps.io.readers._table import TableLayout, read_table
from snps.io.readers.generic import LAYOUTS

logger = logging.getLogger(__name__)

# the generic layouts, skipping comment lines
_LAYOUTS = tuple(replace(layout, comment="#") for layout in LAYOUTS)
# a tab-separated table whose first row names the columns
_COLUMN_ROW_LAYOUT = TableLayout(header=0)

_COLUMNS = re.compile(
    r"#[ \t]*rsid[ \t]+chromosome[ \t]+position[ \t]+genotype[ \t]*", re.IGNORECASE
)
_COLUMN_ROWS = (
    "rsid\tchromosome\tposition\tgenotype\n",
    "rsid\tchromosome\tposition\tgenotype\r\n",
)


def _has_column_row(header: Header) -> bool:
    """Return True if the line after the comments is the tab-separated column row."""
    return header.line_after_comments in _COLUMN_ROWS


def _detect(header: Header) -> bool:
    lines = header.comments.splitlines()
    return bool(lines) and (
        _has_column_row(header) or _COLUMNS.fullmatch(lines[-1]) is not None
    )


def _source(header: Header) -> str:
    return "generic"


def _parse(parse_input: ParseInput) -> ParsedData:
    if _has_column_row(parse_input.header):
        frame = read_table(parse_input.source, _COLUMN_ROW_LAYOUT)
    else:
        frame = read_table(parse_input.source, *_LAYOUTS)
    logger.warning(
        "%s is from an unknown source; it was read as a generic file because its "
        "header names the columns rsid, chromosome, position and genotype. "
        "Check the results.",
        parse_input.source.name,
    )
    return ParsedData(frame)


FORMAT = ReaderFormat(
    name="generic_comments", detect=_detect, parse=_parse, source=_source
)
