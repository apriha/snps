"""Chip cluster overlap and quality control for normalized SNP data."""

from __future__ import annotations

from typing import cast

import numpy as np
import pandas as pd

from snps.data import SNPData
from snps.resources._protocol import ResourceProvider
from snps.resources._provider import default_provider
from snps.results import QCResult, _copy_frame_labels


def compute_cluster_overlap(
    data: SNPData,
    *,
    cluster_overlap_threshold: float,
    resources: ResourceProvider,
) -> tuple[pd.DataFrame, str | None, str | None, str | None, bool]:
    """Return overlap, cluster, chip, version and source mismatch for build 37.

    The cluster descriptions follow Table 2 and Fig. 2 of Lu et al. [1]_.

    References
    ----------
    .. [1] Chang Lu, Bastian Greshake Tzovaras, Julian Gough, A survey of
           direct-to-consumer genotype data, and quality control tool
           (GenomePrep) for research, Computational and Structural
           Biotechnology Journal, Volume 19, 2021, Pages 3747-3754, ISSN
           2001-0370, https://doi.org/10.1016/j.csbj.2021.06.040.
    """
    df = pd.DataFrame(
        data={
            "cluster_id": ["c1", "c3", "c4", "c5", "v5"],
            "company_composition": [
                "23andMe-v4",
                "AncestryDNA-v1, FTDNA, MyHeritage",
                "23andMe-v3",
                "AncestryDNA-v2",
                "23andMe-v5, LivingDNA",
            ],
            "chip_base_deduced": [
                "HTS iSelect HD",
                "OmniExpress",
                "OmniExpress plus",
                "OmniExpress plus",
                "Illumina GSAs",
            ],
            "snps_in_cluster": [0] * 5,
            "snps_in_common": [0] * 5,
        }
    )
    df = df.set_index("cluster_id")

    self_snps = data._frame[["chrom", "pos"]].drop_duplicates()
    chip_clusters = resources.get_chip_clusters()

    for cluster in df.index.values:
        cluster_snps = chip_clusters.loc[chip_clusters.clusters.str.contains(cluster)][
            ["chrom", "pos"]
        ]
        df.loc[cluster, "snps_in_cluster"] = len(cluster_snps)
        df.loc[cluster, "snps_in_common"] = len(
            self_snps.merge(cluster_snps, how="inner")
        )

    df["overlap_with_cluster"] = df.snps_in_common / df.snps_in_cluster
    df["overlap_with_self"] = df.snps_in_common / len(self_snps)

    max_overlap = cast(str, df.overlap_with_cluster.idxmax())

    chip_version = None
    if (
        df.overlap_with_cluster.loc[max_overlap] > cluster_overlap_threshold
        and df.overlap_with_self.loc[max_overlap] > cluster_overlap_threshold
    ):
        chip = df.chip_base_deduced.loc[max_overlap]
        company_composition = df.company_composition.loc[max_overlap]
        source = data._source_summary
        source_mismatch = source not in company_composition
        if not source_mismatch and source in ("23andMe", "AncestryDNA"):
            i = company_composition.find("v")
            chip_version = company_composition[i : i + 2]
        return df, max_overlap, chip, chip_version, source_mismatch

    return df, None, None, None, False


def identify_low_quality_snps(
    data: SNPData,
    *,
    cluster: str,
    low_quality_snps: pd.DataFrame,
    by_rsid: bool,
) -> pd.Index:
    """Return the rsIDs or row positions of low-quality SNPs."""
    self_snps = data._frame[["chrom", "pos"]]
    if not by_rsid:
        # A repeated rsID can occur at different positions.
        self_snps.index = pd.RangeIndex(len(self_snps), name="row")
    cluster_snps = low_quality_snps.loc[low_quality_snps.cluster.str.contains(cluster)][
        ["chrom", "pos"]
    ]
    # keep index after merge; https://stackoverflow.com/a/11982843
    merged = (
        self_snps.reset_index()
        .merge(cluster_snps, how="inner")
        .set_index("rsid" if by_rsid else "row")
    )
    return merged.index


def quality_control(
    data: SNPData,
    *,
    cluster_overlap_threshold: float = 0.95,
    resources: ResourceProvider | None = None,
) -> QCResult:
    """Remove low-quality SNPs for the best matching chip cluster.

    Both overlap fractions must exceed the threshold. If no cluster matches,
    all rows are retained.

    Raises
    ------
    ValueError
        If the SNP coordinates are not on build 37.
    """
    if data.build != 37:
        raise ValueError("Quality control requires build 37 coordinates")
    if resources is None:
        resources = default_provider()
    overlap, cluster, chip, chip_version, _ = compute_cluster_overlap(
        data,
        cluster_overlap_threshold=cluster_overlap_threshold,
        resources=resources,
    )
    remove = np.zeros(len(data._frame), dtype=bool)
    if cluster is not None:
        rows = identify_low_quality_snps(
            data,
            cluster=cluster,
            low_quality_snps=resources.get_low_quality_snps(),
            by_rsid=False,
        )
        remove[rows] = True

    kept = data._frame.loc[~remove] if remove.any() else data._frame.copy()
    return QCResult(
        data.with_frame(_copy_frame_labels(kept)),
        data.frame.loc[remove],
        cluster,
        chip,
        chip_version,
        overlap,
    )
