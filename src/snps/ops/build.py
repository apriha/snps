"""Build detection from marker positions."""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Callable

import pandas as pd

from snps.constants import BUILD_MARKER_SNPS, VALID_BUILDS
from snps.data import SNPData

MixedBuildReporter = Callable[[Counter[int], int], None]


def _build_votes(data: SNPData) -> Counter[int]:
    frame = data._frame
    rows = frame.index.get_indexer_for(pd.Index(BUILD_MARKER_SNPS))
    markers = frame.iloc[rows[rows >= 0]]
    loci: dict[str, set[tuple[str, int]]] = defaultdict(set)
    for rsid, chrom, pos in zip(
        markers.index, markers["chrom"], markers["pos"], strict=True
    ):
        loci[rsid].add((chrom, pos))

    votes: Counter[int] = Counter()
    for rsid, coordinates in loci.items():
        marker = BUILD_MARKER_SNPS[rsid]
        for build in VALID_BUILDS:
            if coordinates == {(marker["chrom"], marker[build])}:
                votes[build] += 1
                break
    return votes


def detect_build(
    data: SNPData, *, report_mixed: MixedBuildReporter | None = None
) -> int:
    """Return the unique leader in marker votes, or 0 for a tie or no votes."""
    votes = _build_votes(data)
    top_count = max(votes.values(), default=0)
    leaders = [build for build, count in votes.items() if count == top_count]
    inferred = leaders[0] if len(leaders) == 1 else 0
    if len(votes) > 1 and report_mixed is not None:
        report_mixed(votes, inferred)
    return inferred
