"""Format descriptors for raw data files and the detection that picks one."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING

import pandas as pd

if TYPE_CHECKING:
    from snps.io.readers._source import InputSource
    from snps.resources import ResourceProvider


@dataclass(frozen=True, slots=True)
class Header:
    """Start of a raw data file, which is all that format detection looks at.

    Attributes
    ----------
    first_line : str
        first line of the file
    comments : str
        leading comment lines, after any blank lines, or the ``[Header]`` section
    line_after_comments : str
        first line after any leading blank lines and comments; empty if there is
        none
    """

    first_line: str
    comments: str
    line_after_comments: str = ""


@dataclass(frozen=True, slots=True)
class ParseInput:
    """Everything a parser receives.

    Attributes
    ----------
    source : InputSource
        the file, which opens streams of its plain data
    header : Header
        start of the file
    resources : ResourceProvider
        provider of external resources
    rsids : frozenset of str
        rsids to extract from a VCF file; empty for all
    """

    source: InputSource
    header: Header
    resources: ResourceProvider
    rsids: frozenset[str]


@dataclass(frozen=True, slots=True, eq=False)
class ParsedData:
    """What a parser returns.

    Attributes
    ----------
    frame : pandas.DataFrame
        parsed SNPs; may carry a boolean ``phased`` column
    phased : bool
        whether the whole file is phased
    build : int
        build found in the file itself, or 0
    unannotated_vcf : bool
        whether a VCF had no records with a populated ID
    """

    frame: pd.DataFrame
    phased: bool = False
    build: int = 0
    unannotated_vcf: bool = False

    def frame_with_phase(self) -> pd.DataFrame:
        """Include phase for called genotypes when the parser reports whole-file phase."""
        if self.phased and "phased" not in self.frame.columns:
            return self.frame.assign(phased=self.frame["genotype"].notna())
        return self.frame


@dataclass(frozen=True, slots=True)
class FileMetadata:
    """Source label, coordinate build and original build found in the header."""

    source: str
    build: int | None = None
    build_original: int | None = None


@dataclass(frozen=True, slots=True)
class ReaderFormat:
    """Description of one raw data file format.

    Attributes
    ----------
    name : str
        unique key of the format, reported as the source unless ``source`` is set
    detect : callable
        returns whether a header belongs to this format
    parse : callable
        returns the parsed file, or None if its layout is not supported
    source : callable or None
        returns the source to report for a header: ``""`` if the file does not
        name one, or None if its layout is not supported
    metadata : callable or None
        optional format-specific header metadata, including the build
    """

    name: str
    detect: Callable[[Header], bool]
    parse: Callable[[ParseInput], ParsedData | None]
    source: Callable[[Header], str | None] | None = None
    metadata: Callable[[Header], FileMetadata] | None = None

    def inspect(self, header: Header) -> FileMetadata | None:
        """Return the source and any structured metadata, if the layout is supported."""
        if self.metadata is not None:
            return self.metadata(header)
        source = self.source(header) if self.source is not None else self.name
        return FileMetadata(source) if source is not None else None


def detect(header: Header, formats: Sequence[ReaderFormat]) -> ReaderFormat | None:
    """Find the format of a file from its header.

    Parameters
    ----------
    header : Header
        start of the file
    formats : sequence of ReaderFormat
        formats to try, in order

    Returns
    -------
    ReaderFormat or None
        first format that claims the header, or None if none does
    """
    for fmt in formats:
        if fmt.detect(header):
            return fmt
    return None
