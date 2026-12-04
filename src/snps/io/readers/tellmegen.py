"""tellmeGen raw data files.

https://www.tellmegen.com
"""

from __future__ import annotations

import pandas as pd

from snps.io.readers._registry import Header, ParsedData, ParseInput, ReaderFormat
from snps.io.readers._table import TableLayout, read_table

_LAYOUT = TableLayout(comment=None, skiprows=1, index=None)

# some files start with comment lines, the last of which names the columns
_COMMENTS_LAYOUT = TableLayout(index=None)


def _has_comments(header: Header) -> bool:
    return header.first_line.strip() == "# tellmeGen"


def _detect(header: Header) -> bool:
    return (
        _has_comments(header)
        or "rsid\tChromosome\tposition\tgenotype" == header.first_line.strip()
    )


def _parse(parse_input: ParseInput) -> ParsedData:
    resources = parse_input.resources

    layout = _COMMENTS_LAYOUT if _has_comments(parse_input.header) else _LAYOUT
    df = read_table(parse_input.source, layout)

    # skip rows without an ID, as for VCF records; they would share the ID "."
    df = df[df["rsid"] != "."]

    # use the external mapping to turn
    # SNP names into rsids where possible
    df = df.merge(
        resources.get_gsa_rsid(),  # type: ignore[no-untyped-call]  # snps.resources is untyped
        how="left",  # left-hand join, gsa rsids may be NA
        left_on="rsid",
        right_on="gsaname_rsid",
        suffixes=(None, "_gsa_rsid"),
    )
    df.loc[~pd.isna(df["gsaname_rsid"]), "rsid"] = df.loc[
        ~pd.isna(df["gsaname_rsid"]), "gsarsid"
    ]

    # keep only the columns we want
    df = df.filter(items=("rsid", "chrom", "pos", "genotype"), axis=1)

    # reindex for the new identifiers
    df = df.set_index(["rsid"])

    return ParsedData(df)


FORMAT = ReaderFormat(name="tellmeGen", detect=_detect, parse=_parse)
