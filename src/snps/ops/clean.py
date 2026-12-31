"""Cleaning operations on normalized SNP data."""

from __future__ import annotations

import re
from collections import defaultdict
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass, replace
from functools import partial
from types import MappingProxyType
from typing import cast

import numpy as np
import numpy.typing as npt
import pandas as pd

from snps.constants import PAR_REGIONS
from snps.data import Sex, SNPData, get_empty_snps_dataframe
from snps.ops.build import MixedBuildReporter, detect_build
from snps.ops.sex import determine_sex
from snps.resources._protocol import ResourceProvider
from snps.resources._provider import default_provider
from snps.resources._variation import _par_placements
from snps.results import CleanResult, _copy_report


@dataclass(frozen=True, slots=True, init=False)
class CleanStepResult:
    """Data and normalized reports returned by a cleaning step."""

    data: SNPData
    _reports: Mapping[str, pd.DataFrame]

    def __init__(self, data: SNPData, reports: Mapping[str, pd.DataFrame]) -> None:
        object.__setattr__(self, "data", data)
        object.__setattr__(
            self,
            "_reports",
            {name: _copy_report(frame) for name, frame in reports.items()},
        )

    @property
    def reports(self) -> Mapping[str, pd.DataFrame]:
        """Return a read-only mapping of report names to DataFrame copies."""
        return MappingProxyType(
            {name: _copy_report(frame) for name, frame in self._reports.items()}
        )


CleanStep = Callable[[SNPData, ResourceProvider | None], CleanStepResult]


def _first_rsid(rsid: str) -> str:
    return rsid.split(",", 1)[0]


def rename_rsids(data: SNPData, resources: ResourceProvider | None) -> CleanStepResult:
    """Keep the first ID of compound rsIDs."""
    return CleanStepResult(data.with_frame(data._frame.rename(index=_first_rsid)), {})


def sort(data: SNPData, resources: ResourceProvider | None) -> CleanStepResult:
    """Sort rows by chromosome and position."""
    return CleanStepResult(data.sort(), {})


def _allele_key(genotype: str) -> str:
    if re.fullmatch("[ACGTID]{2}", genotype):
        return min(genotype, genotype[::-1])
    return genotype


def _allele_keys(calls: pd.Series[str]) -> npt.NDArray[np.object_]:
    codes, labels = pd.factorize(calls)
    # Missing observations have code -1.
    keys = np.array([_allele_key(gt) for gt in labels] + [None], dtype=object)
    return keys[codes]


def _resolve_calls(
    first: pd.Series[str],
    second: pd.Series[str],
    *,
    inherited: npt.NDArray[np.bool_] | None,
) -> tuple[npt.NDArray[np.bool_], npt.NDArray[np.bool_]]:
    """Return fill and conflict masks for calls paired by row at the same locus."""
    missing = first.isna().to_numpy()
    called = second.notna().to_numpy()
    conflicts = ~missing & called & (_allele_keys(first) != _allele_keys(second))
    if inherited is not None:
        conflicts |= inherited
    return missing & called & ~conflicts, conflicts


def deduplicate_rsids(
    data: SNPData, resources: ResourceProvider | None
) -> CleanStepResult:
    """Keep one row per rsID and report duplicates in input order.

    Ignore missing calls. Calls with the same alleles agree in either order.
    Keep phase only when the phased calls agree on allele order.

    If calls conflict, leave the genotype missing, flag the conflict and
    include all original rows in the duplicate report.

    Raises
    ------
    ValueError
        If the same rsID occurs at different coordinates.
    """
    cleaned, removed = _deduplicate_rsids(data)
    return CleanStepResult(cleaned, {"duplicate": data.frame.iloc[removed]})


def _deduplicate_rsids(data: SNPData) -> tuple[SNPData, npt.NDArray[np.intp]]:
    """Return resolved data and the original row numbers for the duplicate report."""
    frame = data._frame
    if frame.index.is_unique:
        return data, np.empty(0, dtype=np.intp)

    repeated = frame.index.duplicated(keep=False)
    positions = np.flatnonzero(repeated)
    observations = frame.iloc[positions]
    groups, rsids = pd.factorize(observations.index)
    first = np.flatnonzero(~observations.index.duplicated())
    different = np.zeros(len(groups), dtype=bool)
    for column in ("chrom", "pos"):
        values = observations[column].to_numpy()
        different |= values != values[first][groups]
    if different.any():
        rsid = rsids[int(np.min(groups[different]))]
        raise ValueError(f"Conflicting chromosome or position for {rsid}")

    grouped = observations.groupby(groups, sort=False, observed=True)
    prior = (
        grouped["genotype_conflicted"].transform("any").to_numpy()
        if "genotype_conflicted" in frame
        else None
    )
    genotypes = observations["genotype"].astype(object)
    first_calls = grouped["genotype"].transform("first")
    fill, conflicted = _resolve_calls(genotypes, first_calls, inherited=prior)
    conflicts = np.zeros(len(first), dtype=bool)
    conflicts[groups[conflicted]] = True

    # Keep the first phased call if all phased calls agree on allele order.
    # Otherwise choose the alphabetically first observed genotype,
    # regardless of category order.
    phased = observations["phased"].to_numpy()
    ordered = genotypes.where(phased).groupby(groups, sort=False, observed=True)
    phases = (ordered.nunique().to_numpy() == 1) & ~conflicts
    ranks, labels = pd.factorize(genotypes, sort=True)
    ranks[fill | (phases[groups] & ~phased)] = len(labels)
    ranked = pd.Series(ranks).groupby(groups, sort=False, observed=True)
    representatives = ranked.idxmin().to_numpy()
    report = np.ones(len(observations), dtype=bool)
    report[representatives[~conflicts]] = False

    # Put each representative at its group's first occurrence, even for interleaved IDs.
    keep = ~repeated
    keep[positions[first]] = True
    selected = np.flatnonzero(keep)
    resolved = repeated[selected]
    selected[resolved] = positions[np.where(conflicts, first, representatives)]
    cleaned = frame.iloc[selected]
    cleaned.loc[resolved, "phased"] = phases
    if "phase_set" in cleaned:
        cleaned.loc[resolved & ~cleaned["phased"], "phase_set"] = pd.NA
    if conflicts.any():
        if "genotype_conflicted" not in cleaned:
            cleaned["genotype_conflicted"] = False
        cleaned.loc[resolved, "genotype_conflicted"] = conflicts
        cleaned.loc[cleaned["genotype_conflicted"] & resolved, "genotype"] = None

    return data.with_frame(cleaned), positions[report]


def _legacy_deduplicate_rsids(
    data: SNPData, resources: ResourceProvider | None
) -> CleanStepResult:
    """Keep the first row per rsID and report its duplicates."""
    duplicate = data._frame.index.duplicated(keep="first")
    return CleanStepResult(
        data.with_frame(data._frame.loc[~duplicate]),
        {
            "duplicate": pd.concat(
                [get_empty_snps_dataframe(), data.frame.loc[duplicate]]
            ),
        },
    )


def resolve_build(
    data: SNPData,
    resources: ResourceProvider | None,
    *,
    report_mixed: MixedBuildReporter | None = None,
) -> CleanStepResult:
    """Infer an unknown build, falling back to GRCh37."""
    if not data.build_detected:
        build = detect_build(data, report_mixed=report_mixed)
        data = replace(data, build=build or 37, build_detected=bool(build))
    return CleanStepResult(data, {})


def _shorten_alleles(frame: pd.DataFrame, rows: pd.Index) -> None:
    genotype = frame["genotype"]
    alleles = [call[0] for call in genotype.loc[rows]]
    if isinstance(genotype.dtype, pd.CategoricalDtype):
        missing = pd.Index(alleles).difference(genotype.cat.categories, sort=False)
        if not missing.empty:
            frame["genotype"] = genotype.cat.add_categories(missing)
    frame.loc[rows, "genotype"] = alleles


def _clean_alleles_by_row(
    data: SNPData, chromosomes: tuple[str, ...]
) -> tuple[SNPData, pd.DataFrame]:
    # rsIDs can repeat, so keep row positions as labels until cleanup is complete.
    frame = data._frame.reset_index(drop=True)
    remove: list[int] = []
    shorten: list[int] = []
    for chrom in chromosomes:
        candidates = frame.loc[frame["chrom"] == chrom]
        if chrom != "MT":
            candidates = _non_par(candidates, data.build, chrom)
        if candidates.empty:
            continue
        calls = data.with_frame(candidates)
        remove.extend(calls.heterozygous().index)
        shorten.extend(calls.homozygous().index)

    if shorten:
        rows = pd.Index(shorten)
        _shorten_alleles(frame, rows)
        frame.loc[rows, "phased"] = False
        if "phase_set" in frame:
            frame.loc[rows, "phase_set"] = pd.NA

    frame = frame.drop(remove)
    frame.index = data._frame.index[frame.index]

    report = get_empty_snps_dataframe()
    if remove:
        report = pd.concat([report, data.frame.iloc[remove]])
    return data.with_frame(frame), report


def deduplicate_xy(
    data: SNPData, resources: ResourceProvider | None
) -> CleanStepResult:
    """Shorten non-PAR X and Y homozygotes and report heterozygotes."""
    data, report = _clean_alleles_by_row(data, ("X", "Y"))
    return CleanStepResult(data, {"discrepant_xy": report})


def deduplicate_mt(
    data: SNPData, resources: ResourceProvider | None
) -> CleanStepResult:
    """Shorten MT homozygotes and report heterozygotes."""
    data, report = _clean_alleles_by_row(data, ("MT",))
    return CleanStepResult(data, {"heterozygous_mt": report})


def _legacy_shorten_alleles(data: SNPData, rsids: pd.Index) -> SNPData:
    if rsids.empty:
        return data
    frame = data._frame.copy(deep=False)
    _shorten_alleles(frame, rsids)
    return data.with_frame(frame)


def _deduplicate_xy(
    data: SNPData, report: pd.DataFrame
) -> tuple[SNPData, pd.DataFrame]:
    for chrom in ("X", "Y"):
        discrepant = _non_par(data.heterozygous(chrom), data.build, chrom).index
        report = pd.concat([report, data.frame.loc[discrepant]])
        data = data.with_frame(data._frame.drop(discrepant))
        rsids = _non_par(data.homozygous(chrom), data.build, chrom).index
        data = _legacy_shorten_alleles(data, rsids)
    return data, report


def _legacy_deduplicate_mt(
    data: SNPData, resources: ResourceProvider | None
) -> CleanStepResult:
    frame = data.frame
    heterozygous = frame.loc[data.heterozygous("MT").index].index
    report = pd.concat([get_empty_snps_dataframe(), frame.loc[heterozygous]])
    data = data.with_frame(data._frame.drop(heterozygous))
    data = _legacy_shorten_alleles(data, data.homozygous("MT").index)
    return CleanStepResult(data, {"heterozygous_mt": report})


def assign_par_and_clean_xy(
    data: SNPData,
    resources: ResourceProvider | None,
    *,
    par_rsids: Iterable[str] | None = None,
    sex_chrom: str | None = "X",
    _snps_constructor: bool = False,
) -> CleanStepResult:
    """Assign PAR placements and clean XY using the original sex evidence."""
    # A newly assigned X call must not trigger or suppress cleanup.
    sex = determine_sex(data, chrom=sex_chrom, require_call=not _snps_constructor)
    if par_rsids is not None:
        data = assign_par(
            data, par_rsids, resources if resources is not None else default_provider()
        ).sort()
    if sex is Sex.MALE:
        if _snps_constructor:
            data, report = _deduplicate_xy(data, get_empty_snps_dataframe())
            return CleanStepResult(data, {"discrepant_xy": report})
        return deduplicate_xy(data, resources)
    return CleanStepResult(data, {})


def cleaning_steps(
    *,
    deduplicate: bool = True,
    _snps_constructor: bool = False,
    par_rsids: Iterable[str] | None = None,
    sex_chrom: str | None = "X",
    clean_mt: bool = True,
    report_mixed: MixedBuildReporter | None = None,
) -> tuple[CleanStep, ...]:
    """Sort after deduplication except in the ``SNPs`` constructor."""
    steps: list[CleanStep] = [rename_rsids]
    if not deduplicate:
        steps.append(sort)
    elif _snps_constructor:
        steps.extend((sort, _legacy_deduplicate_rsids))
    else:
        steps.extend((deduplicate_rsids, sort))
    steps.append(partial(resolve_build, report_mixed=report_mixed))
    if par_rsids is not None or sex_chrom is not None:
        steps.append(
            partial(
                assign_par_and_clean_xy,
                par_rsids=par_rsids,
                sex_chrom=sex_chrom,
                _snps_constructor=_snps_constructor,
            )
        )
    if clean_mt:
        steps.append(_legacy_deduplicate_mt if _snps_constructor else deduplicate_mt)
    return tuple(steps)


DEFAULT_STEPS: tuple[CleanStep, ...] = cleaning_steps()


def par_lookup_order(data: SNPData) -> tuple[str, ...]:
    """Return PAR rsIDs in input order after resolving compound IDs."""
    frame = data._frame
    return tuple(
        dict.fromkeys(
            _first_rsid(rsid) for rsid in frame.index[frame["chrom"] == "PAR"].unique()
        )
    )


def clean(
    data: SNPData,
    *,
    steps: Sequence[CleanStep] = DEFAULT_STEPS,
    resources: ResourceProvider | None = None,
) -> CleanResult:
    """Run the selected steps and return cleaned data and reports."""
    reports = {"duplicate": data.frame.iloc[:0]}
    if data.count:
        for step in steps:
            step_result = step(data, resources)
            data = step_result.data
            reports.update(step_result._reports)
    for name in ("discrepant_xy", "heterozygous_mt"):
        if name not in reports:
            reports[name] = get_empty_snps_dataframe()
    return CleanResult(
        data, reports["duplicate"], reports["discrepant_xy"], reports["heterozygous_mt"]
    )


def assign_par(
    data: SNPData, par_rsids: Iterable[str], resources: ResourceProvider
) -> SNPData:
    """Match PAR rows to RefSNP placements by build and position.

    References
    ----------
    1. National Center for Biotechnology Information, Variation Services, RefSNP,
       https://api.ncbi.nlm.nih.gov/variation/v0/
    2. Yates et. al. (doi:10.1093/bioinformatics/btu613),
       `<http://europepmc.org/search/?query=DOI:10.1093/bioinformatics/btu613>`_
    3. Zerbino et. al. (doi.org/10.1093/nar/gkx1098), https://doi.org/10.1093/nar/gkx1098
    4. Sherry ST, Ward MH, Kholodov M, Baker J, Phan L, Smigielski EM, Sirotkin K.
       dbSNP: the NCBI database of genetic variation. Nucleic Acids Res. 2001 Jan 1;
       29(1):308-11.
    5. Database of Single Nucleotide Polymorphisms (dbSNP). Bethesda (MD): National Center
       for Biotechnology Information, National Library of Medicine. dbSNP accession:
       rs28736870, rs113313554, and rs758419898 (dbSNP Build ID: 151). Available from:
       http://www.ncbi.nlm.nih.gov/SNP/
    """
    snps = data._frame.copy(deep=False)
    rows = np.flatnonzero((snps["chrom"] == "PAR").to_numpy())
    positions_by_rsid: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for row_index, rsid, position in zip(
        rows, snps.index[rows], snps["pos"].iloc[rows], strict=True
    ):
        if re.fullmatch(r"rs[0-9]+", rsid):
            positions_by_rsid[rsid].append((int(row_index), position))

    matching_rows = []
    possible_builds = None
    detected = data.build_detected
    build = data.build
    for rsid in par_rsids:
        positions = positions_by_rsid.get(rsid)
        if positions is None:
            continue
        snapshot = resources.get_par_lookup(rsid)
        if snapshot is None:
            continue

        candidates: dict[int, dict[int, set[int]]] = defaultdict(
            lambda: defaultdict(set)
        )
        observed = {position for _, position in positions}
        for placement_build, placement_chrom, position in _par_placements(
            snapshot, rsid
        ):
            if position not in observed or (detected and placement_build != build):
                continue
            if placement_chrom == "X":
                candidates[position][placement_build].add(position)
                continue

            regions = PAR_REGIONS[placement_build]
            for region, (y_start, y_stop) in regions["Y"].items():
                if y_start <= position <= y_stop:
                    x_start, _ = regions["X"][region]
                    candidates[position][placement_build].add(
                        x_start + (position - y_start)
                    )

        for row, position in positions:
            if position in candidates:
                matches = candidates[position]
                matching_rows.append((row, matches))
                if possible_builds is None:
                    possible_builds = set(matches)
                else:
                    possible_builds.intersection_update(matches)

    if not detected:
        if possible_builds is None or len(possible_builds) != 1:
            return data
        build = possible_builds.pop()
        data = replace(data, build=build, build_detected=True)

    assigned_rows = []
    x_positions = []
    for row, matches in matching_rows:
        answers = matches.get(build, ())
        if len(answers) == 1:
            assigned_rows.append(row)
            x_positions.append(next(iter(answers)))

    if assigned_rows:
        chrom = snps["chrom"]
        if (
            isinstance(chrom.dtype, pd.CategoricalDtype)
            and "X" not in chrom.cat.categories
        ):
            snps["chrom"] = chrom.cat.add_categories("X")
        snps.iloc[assigned_rows, cast(int, snps.columns.get_loc("chrom"))] = "X"
        snps.iloc[assigned_rows, cast(int, snps.columns.get_loc("pos"))] = np.asarray(
            x_positions, dtype=snps["pos"].to_numpy().dtype
        )
    return data.with_frame(snps)


def _non_par(calls: pd.DataFrame, build: int, chrom: str) -> pd.DataFrame:
    regions = PAR_REGIONS.get(build)
    if regions is None:
        # The legacy cleanup accessed the chrom column of an empty PAR table.
        raise AttributeError(
            "'DataFrame' object has no attribute 'chrom'",
            name="chrom",
            obj=pd.DataFrame(),
        )
    chrom_regions = regions[chrom]
    _, par1_stop = chrom_regions["PAR1"]
    par2_start, _ = chrom_regions["PAR2"]
    return calls.loc[(calls.pos > par1_stop) & (calls.pos < par2_start)]
