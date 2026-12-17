"""Reference sequence of one chromosome, loaded from a gzip-compressed FASTA file."""

from __future__ import annotations

import gzip
import hashlib

import numpy as np
import numpy.typing as npt

_CHUNK_SIZE = 1 << 24  # 16 MiB


class ReferenceSequence:
    """A chromosome reference sequence loaded on demand from a gzip-compressed FASTA file."""

    def __init__(
        self,
        ID: str = "",
        url: str = "",
        path: str = "",
        assembly: str = "",
        species: str = "",
        taxonomy: str = "",
    ) -> None:
        """Initialize a ``ReferenceSequence`` object.

        Parameters
        ----------
        ID : str
            reference sequence chromosome
        url : str
            url to Ensembl reference sequence
        path : str
            path to local reference sequence
        assembly : str
            reference sequence assembly (e.g., "GRCh37")
        species : str
            reference sequence species
        taxonomy : str
            reference sequence taxonomy

        References
        ----------
        1. The Variant Call Format (VCF) Version 4.3 Specification,
           https://samtools.github.io/hts-specs/VCFv4.3.pdf
        """
        self._ID = ID
        self._url = url
        self._path = path
        self._assembly = assembly
        self._species = species
        self._taxonomy = taxonomy
        self.clear()

    def __repr__(self) -> str:
        return f"ReferenceSequence(assembly={self._assembly!r}, ID={self._ID!r})"

    @property
    def ID(self) -> str:
        """Chromosome identifier."""
        return self._ID

    @property
    def chrom(self) -> str:
        """Same as ``ID``."""
        return self._ID

    @property
    def url(self) -> str:
        """URL of the Ensembl reference sequence file."""
        return self._url

    @property
    def path(self) -> str:
        """Path of the local reference sequence file."""
        return self._path

    @property
    def assembly(self) -> str:
        """Assembly of the reference sequence (e.g., "GRCh37")."""
        return self._assembly

    @property
    def build(self) -> str:
        """Build of the reference sequence (e.g., "B37")."""
        return f"B{self._assembly[-2:]}"

    @property
    def species(self) -> str:
        """Species of the reference sequence."""
        return self._species

    @property
    def taxonomy(self) -> str:
        """Taxonomy of the reference sequence."""
        return self._taxonomy

    @property
    def sequence(self) -> npt.NDArray[np.uint8]:
        """Writable array of ASCII base codes."""
        self._load_sequence()
        return self._sequence

    @property
    def md5(self) -> str:
        """Hexadecimal MD5 digest of the bases as read from the FASTA file."""
        self._load_sequence()
        return self._md5

    @property
    def start(self) -> int:
        """1-based start position reported in the FASTA header."""
        self._load_sequence()
        return self._start

    @property
    def end(self) -> int:
        """1-based end position reported in the FASTA header."""
        self._load_sequence()
        return self._end

    @property
    def length(self) -> int:
        """Number of bases in the reference sequence."""
        self._load_sequence()
        return self._sequence.size

    def clear(self) -> None:
        """Discard the loaded sequence. The next access reloads it from disk."""
        self._sequence: npt.NDArray[np.uint8] = np.array([], dtype=np.uint8)
        self._md5 = ""
        self._start = 0
        self._end = 0

    def _load_sequence(self) -> None:
        if not self._sequence.size:
            md5 = hashlib.md5()
            data = bytearray()
            with gzip.open(self._path, "rb") as f:
                first_line = f.readline()
                while chunk := f.read(_CHUNK_SIZE):
                    chunk = chunk.translate(None, b"\n\r")
                    md5.update(chunk)
                    data += chunk

            first_line = first_line.removesuffix(b"\n").removesuffix(b"\r")
            self._start, self._end = self._parse_first_line(
                str(first_line, encoding="utf-8", errors="strict")
            )

            self._md5 = md5.hexdigest()

            # A bytearray lets NumPy expose a writable array without copying the bases.
            self._sequence = np.frombuffer(data, dtype=np.uint8)

    def _parse_first_line(self, first_line: str) -> tuple[int, int]:
        items = first_line.split(":")
        return (
            int(items[items.index(self._ID) + 1]),
            int(items[items.index(self._ID) + 2]),
        )
