"""Helpers for files that tests write and inspect."""

import gzip
import hashlib


def files_in(directory):
    """Return the paths of every file under ``directory``."""
    return {path for path in directory.rglob("*") if path.is_file()}


def sha256(data):
    """Return the known hash of ``data`` in the ``sha256:<hex digest>`` form."""
    return "sha256:" + hashlib.sha256(data).hexdigest()


def write_fasta(path, header, lines, newline=b"\n", final_newline=True):
    """Write a gzip-compressed FASTA file of ``header`` and sequence ``lines``."""
    text = newline.join([header, *lines])
    if final_newline:
        text += newline
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(text))
    return path
