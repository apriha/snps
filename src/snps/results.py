"""Results of operations on SNP data."""

from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

from snps.data import SNPData


def _copy_report(frame: pd.DataFrame) -> pd.DataFrame:
    """Copy report buffers, including category labels, and use a string rsID index."""
    owned = frame.copy()
    owned.index = frame.index.astype("str").copy(deep=True)
    columns = frame.columns.copy(deep=True)
    if isinstance(columns, pd.CategoricalIndex):
        columns = columns.set_categories(
            columns.categories.copy(deep=True), rename=True
        )
    owned.columns = columns
    for column, dtype in owned.dtypes.items():
        if isinstance(dtype, pd.CategoricalDtype):
            categorical = owned[column].cat
            labels = categorical.categories.copy(deep=True)
            owned[column] = categorical.set_categories(labels, rename=True)
    return owned


@dataclass(frozen=True, slots=True, init=False)
class CleanResult:
    """Cleaned data and normalized reports for rows removed during cleaning."""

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
        """Return a detached copy of rows removed as duplicate rsIDs."""
        return _copy_report(self._duplicate)

    @property
    def discrepant_xy(self) -> pd.DataFrame:
        """Return a detached copy of heterozygous non-PAR X and Y calls removed."""
        return _copy_report(self._discrepant_xy)

    @property
    def heterozygous_mt(self) -> pd.DataFrame:
        """Return a detached copy of heterozygous MT calls removed."""
        return _copy_report(self._heterozygous_mt)
