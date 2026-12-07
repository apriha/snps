"""Readers for raw data file formats, in the order detection tries them."""

from __future__ import annotations

import os
from collections.abc import Collection
from typing import BinaryIO

import pandas as pd

from snps.data import SNPData
from snps.exceptions import ParseError, SNPsError, UnsupportedFormatError
from snps.io.readers import (
    _23andme,
    _23mofang,
    adntro,
    ancestry,
    circledna,
    diagnomics,
    dnaland,
    ftdna,
    generic,
    generic_comments,
    genesforgood,
    gsa,
    livingdna,
    mapmygenome,
    myheritage,
    plink,
    sano_dtc,
    selfdecode,
    snps_csv,
    tellmegen,
    wegene,
)
from snps.io.readers._common import detect_build_from_comments
from snps.io.readers._registry import (
    FileMetadata,
    Header,
    ParseInput,
    ReaderFormat,
    detect,
)
from snps.io.readers._source import InputSource
from snps.io.vcf.reader import FORMAT as VCF_FORMAT
from snps.resources import ResourceProvider, get_default_provider

__all__ = ["formats", "read_file"]

# detection uses the first format that claims a header, and several claims overlap
_FORMATS: tuple[ReaderFormat, ...] = (
    snps_csv.FORMAT,
    VCF_FORMAT,
    _23andme.FORMAT,
    ancestry.FORMAT,
    ftdna.FTDNA,
    ftdna.FAMFINDER,
    myheritage.FORMAT,
    livingdna.FORMAT,
    mapmygenome.FORMAT,
    tellmegen.FORMAT,
    _23mofang.FORMAT,
    adntro.FORMAT,
    wegene.FORMAT,
    diagnomics.FORMAT,
    sano_dtc.FORMAT,
    generic.FORMAT,
    genesforgood.FORMAT,
    dnaland.FORMAT,
    selfdecode.FORMAT,
    gsa.SANO,
    gsa.CODIGO46,
    gsa.GSA,
    circledna.FORMAT,
    plink.FORMAT,
    # last, so that it only claims files that no other format does
    generic_comments.FORMAT,
)


def formats() -> tuple[ReaderFormat, ...]:
    """Return the known formats, in the order detection tries them."""
    return _FORMATS


def _problem(exc: Exception) -> str:
    """Describe what a parser found wrong with a file."""
    if isinstance(exc, UnicodeDecodeError):
        return "the file could not be decoded as text"
    if isinstance(exc, pd.errors.ParserError):
        return f"rows do not have the expected fields ({exc})"
    if isinstance(exc, KeyError):
        return f"expected column or field {exc} is missing"
    if isinstance(exc, IndexError):
        return f"a row or field is shorter than expected ({exc})"
    return f"unexpected value ({exc})"


def _parse_error(
    name: str, format_name: str, problem: str, *, advise: bool = True
) -> ParseError:
    """Return the error for a file in a recognized format that cannot be parsed."""
    message = f"Cannot read {name} ({format_name} format): {problem.rstrip('.')}"
    if advise:
        message += "; check that the file is complete and unmodified"
    return ParseError(message + ".")


def _inspect_format(
    fmt: ReaderFormat, header: Header, name: str
) -> FileMetadata | None:
    """Read header metadata and attach the input to malformed declarations."""
    try:
        return fmt.inspect(header)
    except ParseError as exc:
        raise _parse_error(name, fmt.name, str(exc), advise=False) from exc


def _unsupported_layout(name: str, format_name: str) -> UnsupportedFormatError:
    """Return the error for a file in a recognized format with an unknown layout."""
    return UnsupportedFormatError(
        f"{name} appears to be in {format_name} format, "
        "but its column layout is not supported."
    )


def _raised_by(exc: BaseException, resources: ResourceProvider) -> bool:
    """Return whether a method of ``resources`` is in the traceback of ``exc``."""
    tb = exc.__traceback__
    while tb is not None:
        if tb.tb_frame.f_locals.get("self") is resources:
            return True
        tb = tb.tb_next
    return False


def read_file(
    file: str | os.PathLike[str] | bytes | BinaryIO,
    *,
    resources: ResourceProvider | None = None,
    rsids: Collection[str] = (),
) -> SNPData:
    """Read SNPs from a raw data file.

    Parameters
    ----------
    file : str, os.PathLike, bytes or binary file object
        file to read, as for ``SNPs``
    resources : ResourceProvider, optional
        provider of external resources; defaults to the default provider
    rsids : collection of str, optional
        rsids to extract from a VCF file; empty for all

    Returns
    -------
    SNPData
        SNPs in the order of the file and not cleaned, with the source of the
        file and the build named by the file (0 if it names none)

    Raises
    ------
    TypeError
        if ``file`` is not a path, bytes or a binary file object
    ValueError
        if ``file`` is a closed file object
    FileNotFoundError
        if no file exists at the path
    IsADirectoryError
        if the path is a directory
    UnsupportedFormatError
        if the file is in no supported format or layout, or is a zip archive
        that does not hold exactly one raw data file
    ParseError
        if the file is in a supported format but its content cannot be parsed,
        or its compressed data is corrupt or truncated

    Errors raised in a method of ``resources`` pass through unchanged.

    A VCF with no records containing a populated ``ID`` raises ``UnsupportedFormatError``.
    """
    data, _ = _read_file(file, resources=resources, rsids=rsids)
    return data


def _read_file(
    file: str | os.PathLike[str] | bytes | BinaryIO,
    *,
    resources: ResourceProvider | None = None,
    rsids: Collection[str] = (),
    allow_unannotated_vcf: bool = False,
) -> tuple[SNPData, bool]:
    """Read a file, with an option for the legacy empty VCF result."""
    with InputSource(file) as source:
        name = source.name
        try:
            header = source.header()
        except UnicodeDecodeError as exc:
            raise UnsupportedFormatError(
                f"{name} is not a text raw data file in a supported format."
            ) from exc

        fmt = detect(header, formats())
        if fmt is None:
            raise UnsupportedFormatError(
                f"{name} is not in a supported raw data format; "
                "check that it is a genotype raw data file."
            )

        metadata = _inspect_format(fmt, header, name)
        if metadata is None:
            raise _unsupported_layout(name, fmt.name)

        if resources is None:
            resources = get_default_provider()  # type: ignore[no-untyped-call]  # snps.resources is untyped

        try:
            parsed = fmt.parse(ParseInput(source, header, resources, frozenset(rsids)))
            if parsed is None:
                raise _unsupported_layout(name, fmt.name)
            if parsed.unannotated_vcf and not allow_unannotated_vcf:
                raise UnsupportedFormatError(
                    f"Cannot read {name} (vcf format): no records have a populated ID. "
                    "Use a genotyped VCF with rsIDs."
                )
            build = metadata.build
            if fmt.metadata is None:
                build = parsed.build or detect_build_from_comments(header.comments)
            build_original = metadata.build_original
            if build_original is None:
                build_original = build
        except ParseError as exc:
            if source.raised(exc):
                # its message already names the input
                raise
            raise _parse_error(name, fmt.name, str(exc), advise=False) from exc
        except SNPsError:
            raise
        except (
            ValueError,
            KeyError,
            IndexError,
            TypeError,
            pd.errors.ParserError,
            UnicodeDecodeError,
        ) as exc:
            # a failure inside the provider is not a fault of the file
            if _raised_by(exc, resources):
                raise
            raise _parse_error(name, fmt.name, _problem(exc)) from exc

    data = SNPData(
        parsed.frame_with_phase(),
        build=build or 0,
        build_detected=bool(build),
        build_original=build_original or 0,
        source=tuple(metadata.source.split(", ")),
    )
    return data, parsed.unannotated_vcf
