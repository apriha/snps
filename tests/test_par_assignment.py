from collections.abc import Mapping

import pytest

from snps import SNPs
from snps.exceptions import ResourceError
from tests.support import FakeResources


class RecordingResources(FakeResources):
    def __init__(self, **snapshots: Mapping[str, object]) -> None:
        super().__init__()
        self.snapshots = snapshots
        self.lookups: list[str] = []

    def get_par_lookup(self, rsid: str) -> Mapping[str, object] | None:
        self.lookups.append(rsid)
        if rsid in self.snapshots:
            return self.snapshots[rsid]
        return super().get_par_lookup(rsid)


def _placement(seq_id: str, assembly: str, position: int) -> dict[str, object]:
    return {
        "seq_id": seq_id,
        "placement_annot": {"seq_id_traits_by_assembly": [{"assembly_name": assembly}]},
        "alleles": [{"allele": {"spdi": {"position": position}}}],
    }


def _snapshot(*placements: dict[str, object]) -> dict[str, object]:
    return {"primary_snapshot_data": {"placements_with_allele": list(placements)}}


def _read(rows: bytes, resources: FakeResources) -> SNPs:
    return SNPs(
        b"rsid,chromosome,position,genotype\n" + rows,
        deduplicate=False,
        assign_par_snps=True,
        deduplicate_XY_chrom=False,
        resources=resources,
    )


def _rows(sample: SNPs) -> list[tuple[str, str, int, str]]:
    return list(sample.snps[["chrom", "pos", "genotype"]].itertuples(name=None))


def test_repeated_par_calls_share_one_lookup() -> None:
    resources = RecordingResources()
    sample = _read(
        b"rs28736870,PAR,220770,AA\n"
        b"rs28736870,PAR,220770,AG\n"
        b"rs28736870,PAR,220769,CC\n"
        b"rs28736870,1,220770,TT\n",
        resources,
    )

    # The GRCh37 X placement at 220769 + 1 matches only the two PAR calls at 220770.
    assert resources.lookups == ["rs28736870"]
    assert sample.build == 37
    assert sample.build_detected
    rows = _rows(sample)
    assert rows[0] == ("rs28736870", "1", 220770, "TT")
    assert sorted(rows[1:3]) == [
        ("rs28736870", "X", 220770, "AA"),
        ("rs28736870", "X", 220770, "AG"),
    ]
    assert rows[3:] == [("rs28736870", "PAR", 220769, "CC")]


def test_distinct_par_positions_converge_on_one_grch37_x_position() -> None:
    snapshot = _snapshot(
        _placement("NC_000024.9", "GRCh37.p13", 170769),
        _placement("NC_000023.10", "GRCh37.p13", 220769),
    )
    sample = _read(
        b"rs101,PAR,170770,AA\nrs101,PAR,220770,AG\n",
        RecordingResources(rs101=snapshot),
    )

    # Y 170770 maps to X 60001 + (170770 - 10001) = 220770. X 220770 stays put.
    assert sorted(_rows(sample)) == [
        ("rs101", "X", 220770, "AA"),
        ("rs101", "X", 220770, "AG"),
    ]
    assert sample.build == 37
    assert sample.build_detected


@pytest.mark.parametrize("y_first", [False, True])
def test_agreeing_grch38_placements_assign_once(y_first: bool) -> None:
    x = _placement("NC_000023.11", "GRCh38.p14", 304102)
    y = _placement("NC_000024.10", "GRCh38.p14", 304102)
    snapshot = _snapshot(y, x) if y_first else _snapshot(x, y)
    sample = _read(b"rs101,PAR,304103,AG\n", RecordingResources(rs101=snapshot))

    # Both PAR1 regions start at 10001, so X and Y agree on X 304102 + 1.
    assert _rows(sample) == [("rs101", "X", 304103, "AG")]
    assert sample.build == 38
    assert sample.build_detected


def test_grch38_y_par2_includes_its_first_base() -> None:
    resources = RecordingResources(
        rs102=_snapshot(_placement("NC_000024.10", "GRCh38.p14", 56887901)),
        rs101=_snapshot(_placement("NC_000024.10", "GRCh38.p14", 56887902)),
    )
    sample = _read(b"rs102,PAR,56887902,AA\nrs101,PAR,56887903,AG\n", resources)

    # Y 56887903 has offset zero from the PAR2 start. The preceding base is outside.
    assert resources.lookups == ["rs102", "rs101"]
    assert _rows(sample) == [
        ("rs101", "X", 155701383, "AG"),
        ("rs102", "PAR", 56887902, "AA"),
    ]
    assert sample.build == 38
    assert sample.build_detected


def test_grch38_y_par2_includes_its_last_base() -> None:
    resources = RecordingResources(
        rs101=_snapshot(_placement("NC_000024.10", "GRCh38.p14", 57217414)),
        rs102=_snapshot(_placement("NC_000024.10", "GRCh38.p14", 57217415)),
    )
    sample = _read(b"rs101,PAR,57217415,AG\nrs102,PAR,57217416,AA\n", resources)

    # The last base of Y PAR2 maps to X 155701383 + (57217415 - 56887903) = 156030895.
    assert _rows(sample) == [
        ("rs101", "X", 156030895, "AG"),
        ("rs102", "PAR", 57217416, "AA"),
    ]


def test_ambiguous_build_leaves_par_unassigned() -> None:
    snapshot = _snapshot(
        _placement("NC_000023.10", "GRCh37.p13", 304102),
        _placement("NC_000023.11", "GRCh38.p14", 304102),
    )
    sample = _read(b"rs101,PAR,304103,AA\n", RecordingResources(rs101=snapshot))

    # Both builds match 304102 + 1. The fallback 37 cannot resolve the tie.
    assert _rows(sample) == [("rs101", "PAR", 304103, "AA")]
    assert sample.build == 37
    assert not sample.build_detected


@pytest.mark.parametrize(
    "snapshot",
    [{}, _snapshot(_placement("NC_000023.10", "GRCh37.p13", True))],
    ids=["missing-primary-snapshot", "boolean-position"],
)
def test_invalid_lookup_identifies_the_resource(snapshot: Mapping[str, object]) -> None:
    # Missing placements and a boolean SPDI coordinate both invalidate the response.
    with pytest.raises(ResourceError) as exc:
        _read(b"rs101,PAR,220770,AA\n", RecordingResources(rs101=snapshot))
    assert "https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/101" in str(exc.value)


def test_detected_grch38_excludes_grch37_and_missing_placements() -> None:
    resources = RecordingResources()
    sample = _read(
        b"rs3094315,1,817186,AA\n"
        b"rs28736870,PAR,220770,AG\n"
        b"rs990001,PAR,300000,CC\n"
        b"rs990001,PAR,300001,TT\n",
        resources,
    )

    # rs3094315 at 817186 establishes GRCh38. The only X match is on GRCh37,
    # and rs990001 has no placement for either call.
    assert sample.build == 38
    assert sample.build_detected
    assert resources.lookups == ["rs28736870", "rs990001"]
    assert _rows(sample) == [
        ("rs3094315", "1", 817186, "AA"),
        ("rs28736870", "PAR", 220770, "AG"),
        ("rs990001", "PAR", 300000, "CC"),
        ("rs990001", "PAR", 300001, "TT"),
    ]


def test_invalid_patch_name_supplies_no_build_evidence() -> None:
    snapshot = _snapshot(_placement("NC_000023.10", "GRCh37.bad", 304102))
    sample = _read(b"rs101,PAR,304103,AA\n", RecordingResources(rs101=snapshot))

    # The position matches, but the invalid patch leaves 37 as the fallback.
    assert _rows(sample) == [("rs101", "PAR", 304103, "AA")]
    assert sample.build == 37
    assert not sample.build_detected


def test_second_par_marker_resolves_an_ambiguous_build() -> None:
    resources = RecordingResources(
        rs101=_snapshot(
            _placement("NC_000023.10", "GRCh37.p13", 304102),
            _placement("NC_000023.11", "GRCh38.p14", 304102),
        ),
        rs102=_snapshot(_placement("NC_000023.11", "GRCh38.p14", 304103)),
    )
    sample = _read(b"rs101,PAR,304103,AA\nrs102,PAR,304104,AG\n", resources)

    # rs101 matches both builds, but only GRCh38 also matches rs102 at 304103 + 1.
    assert sample.build == 38
    assert sample.build_detected
    assert _rows(sample) == [
        ("rs101", "X", 304103, "AA"),
        ("rs102", "X", 304104, "AG"),
    ]


@pytest.mark.parametrize("par_call", ["AA", "--"])
@pytest.mark.parametrize("y_call", ["TG", "TT"])
def test_new_x_placement_does_not_trigger_xy_cleanup(
    par_call: str, y_call: str
) -> None:
    data = (
        "rsid,chromosome,position,genotype\n"
        f"rs113313554,PAR,535258,{par_call}\n"
        f"rs9,Y,7000000,{y_call}\n"
    )
    sample = SNPs(data.encode(), assign_par_snps=True, resources=FakeResources())

    # GRCh37 PAR1 adds 60001 - 10001 to Y 535258. No original X enabled cleanup.
    x, y = _rows(sample)
    assert x[:3] == ("rs113313554", "X", 585258)
    if par_call == "--":
        assert sample.snps["genotype"].isna().at["rs113313554"]
    else:
        assert x[3] == par_call
    assert y == ("rs9", "Y", 7000000, y_call)
    assert sample.discrepant_XY.empty


def test_original_x_homozygote_enables_xy_cleanup() -> None:
    sample = SNPs(
        b"rsid,chromosome,position,genotype\n"
        b"rs1,X,7500000,TT\n"
        b"rs113313554,PAR,535258,AG\n"
        b"rs9,Y,7000000,TG\n",
        assign_par_snps=True,
        resources=FakeResources(),
    )

    # The original X TT enables cleanup. Only TT and TG lie outside PAR1.
    assert _rows(sample) == [
        ("rs113313554", "X", 585258, "AG"),
        ("rs1", "X", 7500000, "T"),
    ]
    discrepant = sample.discrepant_XY[["chrom", "pos", "genotype"]]
    assert list(discrepant.itertuples(name=None)) == [("rs9", "Y", 7000000, "TG")]


_REPEATED_PAR_ROWS = b"rs91,PAR,21000,AA\nrs92,PAR,20000,CC\nrs91,PAR,23000,TT\n"


def test_par_lookups_follow_first_input_occurrence() -> None:
    resources = RecordingResources()
    sample = _read(_REPEATED_PAR_ROWS, resources)

    # rs91 occurs first in the input, even though rs92 sorts first by position.
    assert resources.lookups == ["rs91", "rs92"]
    assert _rows(sample) == [
        ("rs92", "PAR", 20000, "CC"),
        ("rs91", "PAR", 21000, "AA"),
        ("rs91", "PAR", 23000, "TT"),
    ]


def test_par_lookups_skip_ids_removed_by_deduplication() -> None:
    resources = RecordingResources()
    SNPs(
        b"rsid,chromosome,position,genotype\nrs91,1,100,AA\n" + _REPEATED_PAR_ROWS,
        assign_par_snps=True,
        resources=resources,
    )

    # Deduplication leaves no PAR row for rs91, so only rs92 needs a lookup.
    assert resources.lookups == ["rs92"]


def test_assigned_non_par_x_call_is_removed_using_original_x_evidence() -> None:
    sample = SNPs(
        b"rsid,chromosome,position,genotype\n"
        b"rs1,X,7500000,TT\n"
        b"rs113378274,PAR,91941056,AG\n",
        assign_par_snps=True,
        resources=FakeResources(),
    )

    assert sample.build == 37
    assert sample.build_detected
    assert _rows(sample) == [("rs1", "X", 7500000, "T")]
    assert list(sample.discrepant_XY.itertuples(name=None)) == [
        ("rs113378274", "X", 91941056, "AG"),
    ]
