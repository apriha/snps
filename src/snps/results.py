"""Results of operations on SNP data.

Each report property returns a fresh DataFrame. Editing it leaves the stored
result unchanged.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import pandas as pd
from pandas.api.types import is_integer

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


_InputSummary = tuple[tuple[str, ...], pd.Index, int, float | None, int, int]


@dataclass(frozen=True, slots=True, init=False)
class MergeReport:
    """Overlap and discrepancies between each input and the data merged so far.

    The ``input_index`` column links discrepancies to rows in ``summary``.
    Columns ending in ``_added`` hold the incoming dataset's observations.

    Both discrepancy methods return copies in input order, indexed by
    rsID. Empty results retain all columns.
    """

    _inputs: tuple[_InputSummary, ...]
    _discrepant_positions: pd.DataFrame
    _discrepant_genotypes: pd.DataFrame

    def __init__(
        self,
        inputs: Sequence[_InputSummary],
        discrepant_positions: pd.DataFrame,
        discrepant_genotypes: pd.DataFrame,
    ) -> None:
        owned = tuple(
            (
                tuple(source),
                pd.Index(common, dtype="str", name="rsid", copy=True),
                compared,
                concordance,
                positions,
                conflicts,
            )
            for source, common, compared, concordance, positions, conflicts in inputs
        )
        object.__setattr__(self, "_inputs", owned)
        object.__setattr__(
            self, "_discrepant_positions", _copy_report(discrepant_positions)
        )
        object.__setattr__(
            self, "_discrepant_genotypes", _copy_report(discrepant_genotypes)
        )

    @property
    def summary(self) -> pd.DataFrame:
        """Return one row per dataset in input order.

        Returns
        -------
        pandas.DataFrame
            Indexed by zero-based ``input_index``, including empty inputs.
            All counts represent distinct rsIDs per input.

            - ``source`` — Source labels for this input.
            - ``common_count`` — rsIDs shared with earlier inputs, including
              missing calls and position discrepancies.
            - ``compared_count`` — rsIDs with comparable genotypes in both
              this input and the accumulated data.
            - ``concordance`` — Fraction of compared genotypes that agree,
              ignoring allele order. Missing when ``compared_count`` is zero.
            - ``position_discrepancy_count`` — rsIDs newly excluded because
              their chromosomes or positions disagree.
            - ``genotype_discrepancy_count`` — rsIDs with newly detected
              genotype discrepancies at a single location.
        """
        return (
            pd.DataFrame(
                [
                    (source, len(common), compared, concordance, positions, conflicts)
                    for source, common, compared, concordance, positions, conflicts in self._inputs
                ],
                columns=[
                    "source",
                    "common_count",
                    "compared_count",
                    "concordance",
                    "position_discrepancy_count",
                    "genotype_discrepancy_count",
                ],
            )
            .astype({"concordance": "Float64"})
            .rename_axis("input_index")
        )

    def _validate_input_index(self, input_index: int) -> int:
        if not is_integer(input_index):
            raise TypeError("input_index must be an integer")
        if not 0 <= input_index < len(self._inputs):
            raise IndexError("input_index out of range")
        return int(input_index)

    def common_rsids(self, input_index: int) -> pd.Index:
        """Return the rsIDs shared with the data merged before this input.

        Count a shared rsID once at its first occurrence, including missing
        calls and unresolved locations. An inherited exclusion alone adds
        no observation.

        Parameters
        ----------
        input_index : int
            Zero-based position of the input dataset.

        Returns
        -------
        pandas.Index
            Shared rsIDs in the order of the previously merged data.
            The index is empty for the first input.

        Raises
        ------
        TypeError
            If the index is a boolean or is not an integer.
        IndexError
            If the index is negative or outside the input sequence.
        """
        index = self._validate_input_index(input_index)
        return _copy_index(self._inputs[index][1])

    def _select_discrepancies(
        self, table: pd.DataFrame, input_index: int | None
    ) -> pd.DataFrame:
        if input_index is not None:
            index = self._validate_input_index(input_index)
            # Discrepancy rows are grouped in input order.
            input_indices = table["input_index"].to_numpy()
            start, stop = input_indices.searchsorted([index, index + 1])
            table = table.iloc[start:stop]
        return _copy_report(table)

    def discrepant_positions(self, *, input_index: int | None = None) -> pd.DataFrame:
        """Return one pair of observations per newly excluded rsID.

        Each pair shows the first location and the first conflicting
        location on the target build.

        Parameters
        ----------
        input_index : int or None
            Zero-based position of the input dataset, or ``None`` for all inputs.

        Returns
        -------
        pandas.DataFrame
        """
        return self._select_discrepancies(self._discrepant_positions, input_index)

    def discrepant_genotypes(self, *, input_index: int | None = None) -> pd.DataFrame:
        """Return pairs of conflicting genotype calls at the same location.

        Within an input, pair the first non-missing call with each later
        conflicting call using the original coordinates and genotypes.
        Across inputs, show the first disagreement on the target build.

        An rsID may appear in multiple rows.

        Parameters
        ----------
        input_index : int or None
            Zero-based position of the input dataset, or ``None`` for all inputs.

        Returns
        -------
        pandas.DataFrame
        """
        return self._select_discrepancies(self._discrepant_genotypes, input_index)
