"""BGZF-compressed VCF output with an optional tabix index."""

from __future__ import annotations

import errno
import os
from collections.abc import Sequence
from pathlib import Path
from typing import IO

import numpy as np
import numpy.typing as npt

from snps.io.vcf._bgzf import compress
from snps.io.vcf._tabix import tabix_index

# VCF integers are 32-bit; int64 then holds every sum of a position and a length
_INT32 = np.iinfo(np.int32)


def write_compressed(
    file: str | os.PathLike[str] | IO[bytes],
    header: bytes,
    body: bytes,
    *,
    index: bool = False,
    chroms: Sequence[str] = (),
    positions: npt.ArrayLike = (),
    ref_lengths: npt.ArrayLike = (),
    atomic: bool = True,
) -> Path | None:
    """Write a BGZF-compressed VCF file and, optionally, its tabix index.

    Compression and indexing finish before anything is written. A file object is
    written at its current position and left open.

    A path's directory must exist. An existing VCF can be replaced only when ``index``
    is false and no index of it exists.

    A lock file beside the path, ``.<name>.lock``, stops other calls from writing the
    path at the same time; other programs can still change it.

    If writing fails, the files this call wrote are removed. A crash can leave a stale
    lock, which must then be deleted, temporary files, an empty file or the VCF without
    its index, and with ``atomic=False`` a partly written file.

    Parameters
    ----------
    file : str, os.PathLike or binary file object
        destination; a file object must accept all the bytes in a single write, as
        buffered files do
    header : bytes
        header lines, each ending with a newline
    body : bytes
        one record line per site, each ending with a newline
    index : bool
        also write a tabix index, to the path plus ``.tbi``
    chroms : sequence of str
        with ``index``, the chromosome of each record
    positions : array_like of int
        with ``index``, the POS of each record
    ref_lengths : array_like of int
        with ``index``, the length of each record's REF
    atomic : bool
        for a path, write each file under a temporary name, then rename it into place

    Returns
    -------
    pathlib.Path or None
        the VCF path, or None for a file object

    Raises
    ------
    ValueError
        with ``index``, if ``file`` is a file object, ``body`` does not end with a
        newline, ``positions`` or ``ref_lengths`` holds anything but 32-bit integers,
        ``chroms``, ``positions`` or ``ref_lengths`` does not give one value per record
        line, or the records cannot be indexed
    FileExistsError
        if an index exists that htslib would read with the new VCF (``.tbi`` or
        ``.csi``, appended to the path or replacing its last suffix), ``index`` is
        given and the VCF exists, or another call holds the lock
    """
    vcf, tbi = _encode(header, body, index, chroms, positions, ref_lengths)
    if not isinstance(file, (str, os.PathLike)):
        if tbi is not None:
            raise ValueError("an index needs a file path")
        file.write(vcf)
        return None

    path = Path(file)
    indexes = _index_paths(path)
    outputs = [(path, vcf)]
    if tbi is not None:
        # The VCF is written first: htslib warns about an index older than its data.
        outputs.append((path.with_name(path.name + ".tbi"), tbi))
    _publish(outputs, refused=[path, *indexes] if index else indexes, atomic=atomic)
    return path


def _encode(
    header: bytes,
    body: bytes,
    index: bool,
    chroms: Sequence[str],
    positions: npt.ArrayLike,
    ref_lengths: npt.ArrayLike,
) -> tuple[bytes, bytes | None]:
    """Return the compressed VCF and its compressed index, or None without ``index``."""
    if not index:
        return compress(header + body)[0], None

    if body and not body.endswith(b"\n"):
        raise ValueError("the last record line must end with a newline")
    line_stops = np.flatnonzero(np.frombuffer(body, dtype=np.uint8) == ord("\n")) + 1
    begins = _integers(positions, "positions") - 1
    lengths = _integers(ref_lengths, "ref_lengths")
    if not len(line_stops) == len(chroms) == len(begins) == len(lengths):
        raise ValueError(
            f"{len(line_stops)} record lines need as many chromosomes, positions and "
            f"REF lengths, not {len(chroms)}, {len(begins)} and {len(lengths)}"
        )
    line_bounds = len(header) + np.concatenate(([0], line_stops))
    vcf, virtual_bounds = compress(header + body, line_bounds)
    content = tabix_index(
        chroms, begins, begins + lengths, virtual_bounds[:-1], virtual_bounds[1:]
    )
    return vcf, compress(content)[0]


def _integers(values: npt.ArrayLike, name: str) -> npt.NDArray[np.int64]:
    """Validate 32-bit integer values and return them as an int64 array."""
    array = np.asarray(values)
    # NumPy turns booleans among integers into 1 and 0, so a list is checked by element
    booleans = isinstance(values, (list, tuple)) and any(
        isinstance(value, (bool, np.bool_)) for value in values
    )
    if (
        booleans
        or array.ndim != 1
        or (
            array.size > 0
            and (
                array.dtype.kind not in "iu"
                or array.min() < _INT32.min
                or array.max() > _INT32.max
            )
        )
    ):
        raise ValueError(f"{name} must be 32-bit integers")
    return array.astype(np.int64)


def _index_paths(path: Path) -> list[Path]:
    """Return the index paths htslib looks for beside a VCF, in its lookup order."""
    # htslib adds the suffix to the name, then puts it in place of the name's last
    # suffix, which for a name like ".sample" is the whole name
    stem, dot, _ = path.name.rpartition(".")
    names = [path.name, stem] if dot else [path.name]
    return [path.with_name(name + end) for end in (".csi", ".tbi") for name in names]


def _publish(
    outputs: Sequence[tuple[Path, bytes]], *, refused: Sequence[Path], atomic: bool
) -> None:
    """Write each output file in order, unless a ``refused`` path exists.

    Calls writing the same first path hold the same lock file, so one cannot replace
    files another has just checked or written.
    """
    first = outputs[0][0]
    lock = first.with_name(f".{first.name}.lock")
    lock.touch(exist_ok=False)
    staged: dict[Path, Path] = {}
    written: list[Path] = []
    try:
        if atomic:
            for path, content in outputs:
                temporary = path.with_name(f".{path.name}.{os.urandom(8).hex()}.tmp")
                with temporary.open("xb") as output:
                    staged[path] = temporary
                    output.write(content)
                    output.flush()
                    # Otherwise a crash after the rename can leave an empty file under
                    # the final name.
                    os.fsync(output.fileno())
        # Other programs take no lock, so check as late as possible, and create each
        # refused output exclusively: a file they make after the check fails this call
        # instead of being replaced.
        for path in refused:
            if os.path.lexists(path):
                raise FileExistsError(
                    errno.EEXIST, os.strerror(errno.EEXIST), str(path)
                )
        for path, content in outputs:
            new = path in refused
            if atomic:
                if new:
                    path.touch(exist_ok=False)
                    written.append(path)
                staged[path].replace(path)
            else:
                with path.open("xb" if new else "wb") as output:
                    written.append(path)
                    output.write(content)
    except BaseException:
        for made in [*staged.values(), *written]:
            made.unlink(missing_ok=True)
        raise
    finally:
        lock.unlink(missing_ok=True)
