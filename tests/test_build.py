from __future__ import annotations

from itertools import permutations

import pandas as pd

from snps.data import SNPData
from snps.ops.build import detect_build


def _data(*rows: tuple[str, str, int, str | None]) -> SNPData:
    frame = pd.DataFrame(rows, columns=["rsid", "chrom", "pos", "genotype"])
    frame = frame.astype(
        {"rsid": str, "chrom": "string", "pos": "uint32", "genotype": "string"}
    )
    return SNPData(frame.set_index("rsid"))


def test_wrong_chromosome() -> None:
    # The build 37 position for rs3094315 is on chromosome 1, so 3 gives no vote.
    assert detect_build(_data(("rs3094315", "3", 752566, "AA"))) == 0


def test_single_marker_with_no_call() -> None:
    # The X coordinate alone gives build 36 one vote.
    assert detect_build(_data(("rs964481", "X", 27566744, None))) == 36


def test_agreeing_markers() -> None:
    # Both the chromosome 1 and Y markers vote for build 38.
    data = _data(
        ("rs2500347", "1", 148946169, "AG"),
        ("rs796569383", "Y", 19555586, "T"),
    )
    assert detect_build(data) == 38


def test_unique_leader_ignores_order_and_repetition() -> None:
    # Two markers vote for 37. The repeated marker still gives 38 only one vote.
    minority = ("rs964481", "X", 27638706, "CC")
    markers = (
        ("rs3094315", "1", 752566, "AG"),
        ("rs11928389", "3", 50927009, "AA"),
        minority,
    )
    for rows in permutations(markers):
        assert detect_build(_data(*rows)) == 37
        assert detect_build(_data(*rows, minority)) == 37


def test_tie_even_with_discordant_calls_at_one_locus() -> None:
    # Builds 36 and 38 each have one vote even when a second call disagrees.
    first = ("rs3094315", "1", 742429, "AA")
    second = ("rs11928389", "3", 50889578, "TT")
    assert detect_build(_data(first, second)) == 0
    assert detect_build(_data(first, second, ("rs3094315", "1", 742429, "GG"))) == 0


def test_no_markers() -> None:
    # rs1 gives no vote even at a known marker coordinate.
    assert detect_build(_data(("rs1", "1", 752566, "AG"))) == 0


def test_conflicting_positions() -> None:
    # rs3094315 has both the 36 and 38 positions. Only rs11928389 votes, for 37.
    data = _data(
        ("rs3094315", "1", 742429, "AA"),
        ("rs11928389", "3", 50927009, "TT"),
        ("rs3094315", "1", 817186, "AA"),
    )
    assert detect_build(data) == 37


def test_conflicting_chromosomes() -> None:
    # rs964481 spans two chromosomes. Only rs2500347 votes, for 36.
    rows = (
        ("rs964481", "X", 27656823, "CC"),
        ("rs2500347", "1", 143649677, "AG"),
        ("rs964481", "1", 27656823, "CC"),
    )
    assert detect_build(_data(*rows)) == 36
    assert detect_build(_data(*reversed(rows))) == 36
