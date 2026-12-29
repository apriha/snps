"""Results of operations on SNP data.

Each report property returns a fresh DataFrame. Editing it leaves the stored
result unchanged.
"""

from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

from snps.data import SNPData, _copy_index


def _copy_frame_labels(owned: pd.DataFrame) -> pd.DataFrame:
    """Replace the frame's index, column names and category labels with copies."""
    owned.index = _copy_index(owned.index)
    owned.columns = _copy_index(owned.columns)
    for column, dtype in owned.dtypes.items():
        if isinstance(dtype, pd.CategoricalDtype):
            categorical = owned[column].cat
            labels = categorical.categories.copy(deep=True)
            owned[column] = categorical.set_categories(labels, rename=True)
    return owned


def _copy_report(frame: pd.DataFrame) -> pd.DataFrame:
    """Copy a report and give it a string index."""
    owned = frame.copy()
    owned.index = frame.index.astype("str")
    return _copy_frame_labels(owned)


@dataclass(frozen=True, slots=True, init=False)
class CleanResult:
    """Cleaned data and reports of duplicate rsIDs and removed calls."""

    data: SNPData
    _duplicate: pd.DataFrame
    _discrepant_xy: pd.DataFrame
    _heterozygous_mt: pd.DataFrame

    def __init__(
        self,
        data: SNPData,
        duplicate: pd.DataFrame,
        discrepant_xy: pd.DataFrame,
        heterozygous_mt: pd.DataFrame,
    ) -> None:
        object.__setattr__(self, "data", data)
        object.__setattr__(self, "_duplicate", _copy_report(duplicate))
        object.__setattr__(self, "_discrepant_xy", _copy_report(discrepant_xy))
        object.__setattr__(self, "_heterozygous_mt", _copy_report(heterozygous_mt))

    @property
    def duplicate(self) -> pd.DataFrame:
        """Return removed duplicates and all rows involved in conflicting calls."""
        return _copy_report(self._duplicate)

    @property
    def discrepant_xy(self) -> pd.DataFrame:
        """Return heterozygous non-PAR X and Y calls removed during cleaning."""
        return _copy_report(self._discrepant_xy)

    @property
    def heterozygous_mt(self) -> pd.DataFrame:
        """Return the heterozygous MT calls removed during cleaning."""
        return _copy_report(self._heterozygous_mt)


@dataclass(frozen=True, slots=True, init=False)
class QCResult:
    """Quality-controlled SNPs, low-quality rows and chip cluster evidence."""

    data: SNPData
    _low_quality: pd.DataFrame
    cluster: str | None
    chip: str | None
    chip_version: str | None
    _overlap: pd.DataFrame

    def __init__(
        self,
        data: SNPData,
        low_quality: pd.DataFrame,
        cluster: str | None,
        chip: str | None,
        chip_version: str | None,
        overlap: pd.DataFrame,
    ) -> None:
        object.__setattr__(self, "data", data)
        object.__setattr__(self, "_low_quality", _copy_report(low_quality))
        object.__setattr__(self, "cluster", cluster)
        object.__setattr__(self, "chip", chip)
        object.__setattr__(self, "chip_version", chip_version)
        object.__setattr__(self, "_overlap", _copy_report(overlap))

    @property
    def low_quality(self) -> pd.DataFrame:
        """Return the normalized rows removed by quality control."""
        return _copy_report(self._low_quality)

    @property
    def overlap(self) -> pd.DataFrame:
        """Return overlap counts and fractions indexed by chip cluster ID."""
        return _copy_report(self._overlap)


@dataclass(frozen=True, slots=True, init=False)
class RemapReport:
    """SNPs that could not be mapped to the target build."""

    _unmapped: pd.DataFrame

    def __init__(self, unmapped: pd.DataFrame) -> None:
        object.__setattr__(self, "_unmapped", _copy_report(unmapped))

    @property
    def unmapped(self) -> pd.DataFrame:
        """Return the excluded rows with their original coordinates."""
        return _copy_report(self._unmapped)
