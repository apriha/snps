"""Files from an unknown source whose last comment line names the generic columns."""

from __future__ import annotations

import logging
import re
from dataclasses import replace

from snps.io.readers._registry import Header, ParsedData, ParseInput, ReaderFormat
from snps.io.readers._table import read_table
from snps.io.readers.generic import LAYOUTS

logger = logging.getLogger(__name__)

# the generic layouts, skipping comment lines
_LAYOUTS = tuple(replace(layout, comment="#") for layout in LAYOUTS)

_COLUMNS = re.compile(
    r"#[ \t]*rsid[ \t]+chromosome[ \t]+position[ \t]+genotype[ \t]*", re.IGNORECASE
)


def _detect(header: Header) -> bool:
    lines = header.comments.splitlines()
    return bool(lines) and _COLUMNS.fullmatch(lines[-1]) is not None


def _source(header: Header) -> str:
    return "generic"


def _parse(parse_input: ParseInput) -> ParsedData:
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
