"""Render normalized SNPs as single-sample VCF."""

from __future__ import annotations

from collections.abc import Callable, Iterable
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from snps.constants import REFERENCE_SEQUENCE_CHROMS
from snps.data import SNPData
from snps.io.vcf._common import (
    SYMBOLIC_ALLELES,
    UNPHASED,
    VCF_COLUMNS,
    encode_call,
    reference_bases,
)

if TYPE_CHECKING:
    from snps.resources import ReferenceSequence, ResourceProvider

_OUTPUT_COLUMNS = (*VCF_COLUMNS, "SAMPLE")
_QUALITY_REFERENCE = "per Lu et al.: https://doi.org/10.1016/j.csbj.2021.06.040"


@dataclass(frozen=True, slots=True)
class Options:
    """Legacy VCF output settings and their resolved metadata."""

    alt_unavailable: str
    chrom_prefix: str
    qc_only: bool
    qc_filter: bool
    source: str
    sex: str
    chip: str = ""
    chip_version: str = ""
    cluster: str = ""


@dataclass(frozen=True, slots=True)
class _Task:
    frame: pd.DataFrame
    chrom: str
    assembly: str
    resources: ResourceProvider
    low_quality: pd.Index[str]
    options: Options


@dataclass(frozen=True, slots=True)
class _Chromosome:
    contig: str
    frame: pd.DataFrame
    discrepancies: pd.DataFrame


def render(
    data: SNPData,
    options: Options,
    resources: ResourceProvider,
    low_quality: pd.Index[str],
    parallelize: Callable[
        [Callable[[_Task], _Chromosome], list[_Task]], Iterable[_Chromosome]
    ],
    *,
    version: str,
    date: str,
) -> tuple[str, pd.DataFrame, pd.DataFrame]:
    """Build the header, sample records and reference-position discrepancies."""
    frame = data.frame.assign(phased=data.phased)
    frame = frame.loc[frame["chrom"].isin(REFERENCE_SEQUENCE_CHROMS)]
    tasks = [
        _Task(
            frame.loc[frame["chrom"] == chrom],
            chrom,
            data.assembly,
            resources,
            low_quality,
            options,
        )
        for chrom in frame["chrom"].unique()
    ]
    chromosomes = list(parallelize(_render_chromosome, tasks))
    records = pd.concat([pd.DataFrame(), *(group.frame for group in chromosomes)])
    discrepancies = pd.concat(
        [pd.DataFrame(), *(group.discrepancies for group in chromosomes)]
    )

    comment = [
        "##fileformat=VCFv4.3",
        f"##fileDate={date}",
        f'##source="snps v{version}; https://pypi.org/project/snps/"',
        f'##detectedCompany="{options.source}"',
    ]
    if data.build_original:
        comment.append(f"##detectedOriginalBuild={data.build_original}")
    if options.sex:
        comment.append(f"##detectedSex={options.sex}")
    if (options.qc_only or options.qc_filter) and options.chip:
        chip = f"{options.chip} {options.chip_version}".rstrip()
        comment.append(f'##detectedChip="{chip} {_QUALITY_REFERENCE}"')

    comment.extend(group.contig for group in chromosomes if group.contig)
    has_del = frame["genotype"].str.contains("D", na=False).any()
    has_ins = frame["genotype"].str.contains("I", na=False).any()
    if has_del:
        comment.append(
            '##ALT=<ID=DEL,Description="Deletion relative to the reference">'
        )
    if has_ins:
        comment.append(
            '##ALT=<ID=INS,Description="Insertion of novel sequence relative to the reference">'
        )
    if has_ins or has_del:
        comment.append(
            '##INFO=<ID=SVTYPE,Number=.,Type=String,Description="Type of structural variant: INS (Insertion), DEL (Deletion)">'
        )
        comment.append(
            '##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise structural variation">'
        )
    if options.qc_filter and options.cluster:
        comment.append(
            f'##FILTER=<ID=lq,Description="Low quality SNP {_QUALITY_REFERENCE}">'
        )
    comment.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    comment.append("#" + "\t".join(_OUTPUT_COLUMNS))
    return "\n".join(comment) + "\n", records, discrepancies


def _render_chromosome(task: _Task) -> _Chromosome:
    frame = task.frame
    options = task.options
    if not frame["genotype"].notna().any():
        return _Chromosome("", pd.DataFrame(), pd.DataFrame())

    references: dict[str, ReferenceSequence] = task.resources.get_reference_sequences(  # type: ignore[no-untyped-call]  # Legacy provider
        task.assembly, [task.chrom]
    )
    sequence = references[task.chrom]
    try:
        contig = (
            f"##contig=<ID={options.chrom_prefix}{sequence.ID},URL={sequence.url},"
            f"length={sequence.length},assembly={sequence.build},md5={sequence.md5},"
            f'species="{sequence.species}">'
        )
        if options.qc_only and options.cluster:
            frame = frame.drop(frame.index.intersection(task.low_quality))

        if options.qc_filter and options.cluster:
            frame = frame.assign(filter="PASS")
            frame.loc[frame.index.intersection(task.low_quality), "filter"] = "lq"

        frame = frame.reset_index()
        records = pd.DataFrame(columns=_OUTPUT_COLUMNS).astype(
            {
                name: {"POS": np.uint32, "QUAL": np.float32}.get(name, object)
                for name in _OUTPUT_COLUMNS
            }
        )
        records["CHROM"] = options.chrom_prefix + frame["chrom"]
        records["POS"] = frame["pos"]
        records["ID"] = frame["rsid"]
        if options.qc_filter and options.cluster:
            records["FILTER"] = frame["filter"]

        bases, inside = reference_bases(sequence, records["POS"])
        discrepancies = frame.loc[~inside].drop(columns="phased")
        records["REF"] = bases
        records = records.loc[inside]
        records["FORMAT"] = "GT"
    finally:
        sequence.clear()  # type: ignore[no-untyped-call]  # Legacy reference sequence

    calls = frame.loc[records.index, ["genotype", "phased"]]
    if not calls["genotype"].notna().any():
        raise ValueError(
            f"No callable VCF sites remain on chromosome {task.chrom} after filtering"
        )
    haploid = ("Y", "MT") if options.sex == "Female" else ("X", "Y", "MT")
    missing = "." if task.chrom in haploid else UNPHASED.join((".", "."))
    sample_rows: list[tuple[str | None, str, str]] = []
    for ref, (call, phase) in zip(
        records["REF"], calls.itertuples(index=False, name=None), strict=True
    ):
        if pd.isna(call):
            sample_rows.append((None, ".", missing))
        else:
            alt, genotype_field = encode_call(ref, call, phase, options.alt_unavailable)
            sample_rows.append((alt, _info(alt), genotype_field))
    columns = ["ALT", "INFO", "SAMPLE"]
    records[columns] = pd.DataFrame(
        sample_rows, columns=columns, index=records.index, dtype=object
    )
    return _Chromosome(contig, records, discrepancies)


def _info(alt: str) -> str:
    symbolic = [
        allele[1:-1] for allele in alt.split(",") if allele in SYMBOLIC_ALLELES.values()
    ]
    return f"SVTYPE={','.join(symbolic)};IMPRECISE" if symbolic else "."
