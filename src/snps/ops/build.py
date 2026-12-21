"""Build detection from marker positions."""

from __future__ import annotations

from collections import Counter
from collections.abc import Callable

from snps.constants import BUILD_MARKER_SNPS
from snps.data import SNPData


def _build_votes(data: SNPData) -> Counter[int]:
    # Tally the build matched by each marker SNP present, in marker order; see
    # SNPs.detect_build for the marker SNPs and references
    votes: Counter[int] = Counter()
    for rsid, marker_data in BUILD_MARKER_SNPS.items():
        if rsid in data._frame.index:
            # rsids repeat if not deduplicated; use the first row, which
            # deduplication keeps
            pos = data._frame.loc[[rsid], "pos"].iloc[0]
            for build in (37, 38, 36):  # Check most common builds first
                if marker_data[build] == pos:
                    votes[build] += 1
                    break
    return votes


def detect_build(
    data: SNPData, *, report_mixed: Callable[[Counter[int]], None] | None = None
) -> int:
    """Return the build favored by marker votes, or 0 when none match."""
    votes = _build_votes(data)
    if not votes:
        return 0
    if len(votes) > 1 and report_mixed is not None:
        report_mixed(votes)
    return votes.most_common(1)[0][0]
