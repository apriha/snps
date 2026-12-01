"""VCF reader."""

from __future__ import annotations

import io
import logging
import re
from dataclasses import dataclass

import numpy as np
import pandas as pd

from snps.constants import NORMALIZED_DTYPES
from snps.data import _all_calls_phased
from snps.exceptions import ParseError
from snps.io.readers._common import parse_positions
from snps.io.readers._registry import (
    FileMetadata,
    Header,
    ParsedData,
    ParseInput,
    ReaderFormat,
)
from snps.io.vcf._common import (
    VCF_COLUMNS,
    canonical_build,
    contig_builds,
    decode_alleles,
    decode_genotype,
    normalize_contig,
)

logger = logging.getLogger(__name__)
_CONTIG_SEPARATOR = re.compile(r',(?=(?:(?:[^"\\]|\\.)*"(?:(?:[^"\\]|\\.)*"))*[^"]*$)')
_PHASE_SET = re.compile(r"[+-]?[0-9]+")
_FILEFORMAT = re.compile(r"##fileformat=VCFv[0-9]+\.[0-9]+(?:\r?\n)?")
_CONTIG_VALUE = re.compile(r"<[^=<>]+=[^\r\n]+>")
_REQUIRED_COLUMNS = ("CHROM", "POS", "ID", "REF", "ALT")


def _contig_fields(value: str, line: str) -> dict[str, str]:
    if not (value.startswith("<") and value.endswith(">")):
        raise ParseError(f"Contig line is not of the form ##contig=<...>: {line}")
    fields = {}
    for part in _CONTIG_SEPARATOR.split(value[1:-1]):
        key, equals, field = part.partition("=")
        if not equals:
            raise ParseError(f"Contig line has a field without '=': {line}")
        key = key.strip().casefold()
        if key in fields:
            raise ParseError(f"Contig line repeats field {key!r}: {line}")
        fields[key] = field.strip()
    if not fields.get("id"):
        raise ParseError(f"Contig line has no ID: {line}")
    return fields


def _declaration(line: str) -> tuple[str, str] | None:
    """Split a VCF metadata line into a normalized key and its value."""
    if not line.startswith("##"):
        return None
    key, equals, value = line[2:].partition("=")
    if not equals:
        return None
    return key.strip().casefold(), value.strip()


def metadata(header: Header) -> FileMetadata:
    """Read structured source and build declarations from a VCF header."""
    company = ""
    original = None
    evidence: list[tuple[str, set[int]]] = []
    for line in header.comments.splitlines():
        declaration = _declaration(line)
        if declaration is None:
            continue
        key, value = declaration
        if key == "detectedcompany" and not company:
            company = value.removeprefix('"').removesuffix('"')
        elif key == "detectedoriginalbuild":
            declared = canonical_build(value)
            if declared is not None:
                if original is not None and original != declared:
                    raise ParseError(
                        f"Conflicting VCF original build declarations: {original} and {declared}"
                    )
                original = declared
        elif key == "reference":
            if build := canonical_build(value):
                evidence.append((f"reference {value}", {build}))
        elif key == "contig":
            fields = _contig_fields(value, line)
            chrom = fields["id"]
            assembly = fields.get("assembly", "")
            if build := canonical_build(assembly):
                evidence.append((f"contig {chrom} assembly {assembly}", {build}))
            length = fields.get("length", "")
            if matches := contig_builds(chrom, length):
                evidence.append((f"contig {chrom} length {length}", matches))

    builds = (
        set.intersection(*(candidates for _, candidates in evidence))
        if evidence
        else set()
    )
    if evidence and not builds:
        details = ", ".join(
            f"{label} supports {sorted(matches)}" for label, matches in evidence
        )
        raise ParseError(f"Conflicting VCF build evidence: {details}")
    build = builds.pop() if len(builds) == 1 else None
    return FileMetadata(company or "vcf", build, original)


def _column_names(line: str) -> list[str]:
    """Split a VCF column header after removing its leading hash marker."""
    return line.removeprefix("#").split("\t")


@dataclass(frozen=True, slots=True)
class _Columns:
    count: int
    chrom: int
    pos: int
    rsid: int
    ref: int
    alt: int
    format: int | None
    sample: int | None
    multi_sample: bool

    @classmethod
    def from_header(cls, line: str) -> _Columns:
        columns = _column_names(line)
        named = {name: columns.index(name) for name in VCF_COLUMNS if name in columns}
        for name in _REQUIRED_COLUMNS:
            if name not in named:
                raise ParseError(f"VCF column header is missing {name}")
        fixed = set(named.values())
        samples = [index for index in range(len(columns)) if index not in fixed]
        return cls(
            len(columns),
            named["CHROM"],
            named["POS"],
            named["ID"],
            named["REF"],
            named["ALT"],
            named.get("FORMAT"),
            samples[0] if samples else None,
            len(samples) > 1,
        )


def _call(
    format_field: str, sample: str, alleles: list[str]
) -> tuple[str | None, bool, int | None]:
    keys = format_field.split(":")
    if len(set(keys)) != len(keys):
        raise ParseError(f"FORMAT {format_field!r} has duplicate keys")
    if sample == ".":
        return None, False, None
    values = sample.split(":")
    if len(values) > len(keys):
        raise ParseError(
            f"sample {sample!r} has more fields than FORMAT {format_field!r}"
        )
    fields = dict(zip(keys, values, strict=False))
    genotype, phased = decode_genotype(fields.get("GT", "."), alleles)
    ps = fields.get("PS", ".")
    if not phased or ps == ".":
        return genotype, phased, None
    phase_set = int(ps) if _PHASE_SET.fullmatch(ps) else -1
    if not 0 <= phase_set <= 2**31 - 1:
        raise ParseError(f"PS {ps!r} must be an integer from 0 to {2**31 - 1}")
    return genotype, phased, phase_set


def parse(parse_input: ParseInput) -> ParsedData:
    """Parse VCF genotypes in file order, preserving phase.

    Read the first sample and skip records without a variant ID or with
    explicit multi-base alleles. Map symbolic ``<INS>`` and ``<DEL>`` to
    ``I`` and ``D``. Missing and partial genotypes become no-calls.
    Allele indexes outside the allele list raise ``ParseError``.
    """
    rows: list[tuple[str, str, str, str | float, bool, int | None]] = []
    column_header = ""
    columns = None
    annotated = False
    logged_multi_sample = False
    with (
        parse_input.source.open() as buffer,
        io.TextIOWrapper(buffer, encoding="utf-8") as file,
    ):
        for line_number, raw in enumerate(file, 1):
            line = raw.rstrip("\n")
            if line.startswith("#") and not line.startswith("##"):
                names = _column_names(line)
                if "CHROM" in names or len(names) >= len(VCF_COLUMNS):
                    column_header = line
                    columns = None
            elif line and not line.startswith("#"):
                if columns is None:
                    if not column_header:
                        raise ParseError(
                            f"line {line_number}: missing VCF column header"
                        )
                    columns = _Columns.from_header(column_header)
                fields = line.split("\t")
                if len(fields) != columns.count:
                    raise ParseError(
                        f"line {line_number}: expected {columns.count} columns, found {len(fields)}"
                    )
                rsid = fields[columns.rsid]
                if rsid in ("", "."):
                    continue
                annotated = True
                if parse_input.rsids and rsid not in parse_input.rsids:
                    continue
                if columns.format is None or columns.sample is None:
                    raise ParseError(
                        f"line {line_number} ({rsid}): missing FORMAT or sample column"
                    )
                if columns.multi_sample and not logged_multi_sample:
                    logger.info("Multiple samples detected in the vcf file")
                    logged_multi_sample = True
                alleles = decode_alleles(fields[columns.ref], fields[columns.alt])
                if any(len(allele) != 1 for allele in alleles):
                    continue
                try:
                    genotype, phased, ps = _call(
                        fields[columns.format], fields[columns.sample], alleles
                    )
                except ParseError as exc:
                    raise ParseError(f"line {line_number} ({rsid}): {exc}") from exc
                rows.append(
                    (
                        rsid,
                        normalize_contig(fields[columns.chrom]),
                        fields[columns.pos],
                        genotype if genotype is not None else np.nan,
                        phased,
                        ps,
                    )
                )

    frame = pd.DataFrame(
        rows, columns=["rsid", "chrom", "pos", "genotype", "phased", "phase_set"]
    )
    frame["pos"] = parse_positions(frame["pos"])
    invalid = frame["pos"] == 0
    if invalid.any():
        rsid = frame.loc[invalid, "rsid"].iloc[0]
        raise ParseError(f"position for {rsid} must be positive")
    phase_sets = frame.pop("phase_set")
    if phase_sets.notna().any():
        frame["phase_set"] = phase_sets.astype("Int64")
    frame = frame.astype({**NORMALIZED_DTYPES, "phased": bool}).set_index("rsid")
    return ParsedData(frame, _all_calls_phased(frame), unannotated_vcf=not annotated)


def _detect(header: Header) -> bool:
    if not header.first_line.startswith("##"):
        return False
    if _FILEFORMAT.fullmatch(header.first_line):
        return True
    lines = iter(header.comments.replace("\r\n", "\n").split("\n"))
    for line in lines:
        declaration = _declaration(line)
        if "\r" in line or declaration is None:
            continue
        key, value = declaration
        if key == "contig" and _CONTIG_VALUE.fullmatch(value):
            break
    else:
        return False

    for line in lines:
        if line.startswith("#") and not line.startswith("##") and "\r" not in line:
            columns = _column_names(line)
            if all(columns) and all(name in columns for name in _REQUIRED_COLUMNS):
                return True
    return False


FORMAT = ReaderFormat(name="vcf", detect=_detect, parse=parse, metadata=metadata)
