"""ADNTRO raw data files.

https://adntro.com
"""

from __future__ import annotations

from functools import partial

from snps.io.readers._registry import Header, ReaderFormat
from snps.io.readers._table import TableLayout, parse_table

_LAYOUT = TableLayout()


def _detect(header: Header) -> bool:
    return header.first_line.startswith("# ADNTRO GENETICS")


FORMAT = ReaderFormat(
    name="ADNTRO", detect=_detect, parse=partial(parse_table, _LAYOUT)
)
