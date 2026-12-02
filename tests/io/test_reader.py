from functools import partial

import pandas as pd
import pytest

from snps import SNPs
from snps.exceptions import UnsupportedFormatError
from snps.io import Reader
from snps.io.readers import read_file
from snps.io.readers._common import detect_build_from_comments
from snps.io.readers._registry import ParseInput
from snps.io.readers._source import InputSource
from snps.io.vcf.reader import parse
from snps.utils import gzip_file
from tests.support import FakeResources
from tests.support.cases import (
    CASES,
    INPUT,
    ReadCase,
    assert_matches_case,
    homozygous_snps,
    mixed_phase_snps,
)
from tests.support.inputs import (
    INPUT_IDS,
    INPUTS,
    SNPS_EXPORT_BANNER,
    assert_same_data,
    given_as,
    package,
    vcf_bytes,
)


@pytest.mark.parametrize("case", CASES, ids=lambda case: case.id)
@pytest.mark.parametrize(("kind", "packaging"), INPUTS, ids=INPUT_IDS)
def test_read(tmp_path, case, kind, packaging):
    plain = case.path(tmp_path)
    packed = package(plain, packaging, tmp_path / "packed")
    with given_as(packed, kind) as file:
        assert_matches_case(SNPs(file, rsids=case.rsids), case)
    with given_as(packed, kind) as file:
        if case.unannotated_vcf:
            with pytest.raises(UnsupportedFormatError, match="vcf format.*rsIDs"):
                read_file(file)
            return
        data = read_file(file, rsids=case.rsids)
    assert_same_data(data, read_file(plain, rsids=case.rsids))


def test_build_comment_without_assembly_is_unknown():
    assert detect_build_from_comments("# synthetic sample") is None


def test_vcf_strict_read_keeps_mixed_phase_and_duplicate_rsids():
    data = read_file(INPUT / "testvcf_mixed_phase.vcf")
    expected = mixed_phase_snps(deduplicate=False)
    pd.testing.assert_frame_equal(data.frame, expected.drop(columns="phased"))
    pd.testing.assert_series_equal(data.phased, expected["phased"])


@pytest.mark.parametrize("kind", ["str", "bytes", "file"])
def test_read_ftdna_concat_gzip_extra_data(tmp_path, kind):
    # https://www.familytreedna.com

    total_snps1 = 10
    total_snps2 = 10
    # generate content of first file
    s1 = "RSID,CHROMOSOME,POSITION,RESULT\r\n"
    for i in range(0, total_snps1):
        s1 += f'"rs{1 + i}","1","{101 + i}","AA"\r\n'

    # generate content of second file
    s2 = "RSID,CHROMOSOME,POSITION,RESULT\r\n"
    for i in range(0, total_snps2):
        s2 += f'"rs{total_snps1 + 1 + i}","1","{total_snps1 + 101 + i}","AA"\r\n'

    file1 = tmp_path / "ftdna_concat_gzip1.csv"
    file2 = tmp_path / "ftdna_concat_gzip2.csv"
    path = tmp_path / "ftdna_concat_gzip.csv.gz"

    # write and compress individual files
    file1.write_bytes(s1.encode())
    file2.write_bytes(s2.encode())
    gzip_file(str(file1), f"{file1}.gz")
    gzip_file(str(file2), f"{file2}.gz")

    # concatenate gzips and add extra data
    data = (tmp_path / f"{file1.name}.gz").read_bytes()
    data += (tmp_path / f"{file2.name}.gz").read_bytes()
    data += b"extra data"
    path.write_bytes(data)

    case = ReadCase(
        "ftdna_concat_gzip_extra_data",
        path.read_bytes,
        "FTDNA",
        partial(homozygous_snps, total_snps1 + total_snps2),
    )
    with given_as(path, kind) as file:
        assert_matches_case(SNPs(file), case)


def test_read_no_calls_unphased():
    vcf = SNPs(
        vcf_bytes(
            "1\t101\trs1\tA\tT\t.\t.\t.\tGT\t0|1",
            "1\t102\trs2\tA\tT\t.\t.\t.\tGT\t.|.",
            "1\t103\trs3\tA\tT\t.\t.\t.\tGT\t./.",
            "1\t104\trs4\tA\tT\t.\t.\t.\tGT\t.",
        )
    )
    csv = SNPs(
        SNPS_EXPORT_BANNER + b"# Phased: True\n"
        b"rsid,chromosome,position,genotype\nrs1,1,101,AT\nrs2,1,102,--\n"
    )
    assert vcf._data.phased.tolist() == [True, False, False, False]
    assert csv._data.phased.tolist() == [True, False]


def test_vcf_parser_keeps_nullable_phase_sets_in_record_order():
    vcf = vcf_bytes(
        "1\t101\trs1\tA\tT\t.\t.\t.\tGT:PS\t1|0:7",
        "1\t102\trs1\tA\tT\t.\t.\t.\tGT:PS\t0/1:12",
        "1\t103\trs2\tA\tT\t.\t.\t.\tGT:PS\t1|0",
    )
    with InputSource(vcf) as source:
        parsed = parse(
            ParseInput(source, source.header(), FakeResources(), frozenset())
        )

    expected = pd.Series(
        [7, pd.NA, pd.NA],
        index=pd.Index(["rs1", "rs1", "rs2"], name="rsid", dtype=object),
        name="phase_set",
        dtype="Int64",
    )
    pd.testing.assert_series_equal(parsed.frame["phase_set"], expected)


@pytest.mark.parametrize(
    ("declarations", "build", "original"),
    [
        ("##contig=<ID=1,assembly=NCBI36>", 36, 36),
        ("##contig=<ID=1,assembly=b37>", 37, 37),
        ("##contig=<ID=1,assembly=hg19>", 37, 37),
        ("##contig=<ID=1,assembly=hg38>", 38, 38),
        ("##contig=<ID=1,assembly=GRCh38>", 38, 38),
        ("##contig=<ID=1,assembly=Build 38>", 38, 38),
        ("##contig=<ID=1,assembly=B38>", 38, 38),
        ("##reference=gRcH37", 37, 37),
        ('##reference="GRCh38"', 38, 38),
        ("##reference=https://example.invalid/GRCh38", 0, 0),
        ("##contig=<ID=2,length=249250621>", 0, 0),
        ("##contig=<ID=1,length=249250621>", 37, 37),
        ("##contig=<ID=1,length=248956422>", 38, 38),
        ("##contig=<ID=chr2,length=0242193529>", 38, 38),
        (
            "##reference=https://example.invalid/GRCh37\n"
            '##contig=<ID=chr2,description="contig, with comma",length=242193529>',
            38,
            38,
        ),
        ("##contig=<ID=chrMT,length=16571>", 0, 0),
        ("##contig=<ID=chrM,length=16569>", 0, 0),
        ("##reference=GRCh37\n##contig=<ID=chrM,length=16569>", 37, 37),
        ("##contig=<ID=MT,length=16571>\n##contig=<ID=1,length=249250621>", 37, 37),
        ("##reference=GRCh38\n##detectedOriginalBuild=36", 38, 36),
        ("##detectedOriginalBuild=36", 0, 36),
    ],
)
def test_vcf_build_metadata(declarations, build, original):
    data = read_file(
        vcf_bytes(
            "chrM\t101\trs1\tA\tT\t.\t.\t.\tGT\t1",
            metadata=tuple(declarations.splitlines()),
        )
    )
    assert (data.build, data.build_original, data.build_detected) == (
        build,
        original,
        bool(build),
    )
    assert data.frame["chrom"].tolist() == ["M"]


@pytest.mark.parametrize(
    ("declarations", "build", "original"),
    [
        ('##detectedCompany="Example=GRCh38 lab, Other"', 0, 0),
        (
            '##detectedCompany="Example=GRCh38 lab, Other"\n'
            "##contig=<ID=1,assembly=hg38>\n##detectedOriginalBuild=36",
            38,
            36,
        ),
    ],
)
def test_vcf_source_label_is_opaque(declarations, build, original):
    content = vcf_bytes(
        "1\t101\trs1\tA\tT\t.\t.\t.\tGT\t0/1",
        metadata=tuple(declarations.splitlines()),
    )
    data = read_file(content)
    assert data.source == ("Example=GRCh38 lab", "Other")
    assert (data.build, data.build_original) == (build, original)

    result = Reader(content, only_detect_source=True).read()
    assert (result["build"], result["build_original"]) == (build, original)
    snps = SNPs(content, only_detect_source=True)
    assert snps.source == "Example=GRCh38 lab, Other"
    assert (snps.build, snps.build_original) == (build, original)


def test_vcf_uses_named_columns_and_first_sample():
    data = read_file(
        vcf_bytes(
            "chrscaffoldr\trs1\t101\tT\tA\t.\tPASS\tDP:GT\t9:1|0\t8:0/0\t.",
            columns="#CHROM\tID\tPOS\tALT\tREF\tINFO\tFILTER\tFORMAT\tFirst\tSecond\tQUAL",
        )
    )
    assert data.frame.loc["rs1"].tolist() == ["scaffoldr", 101, "TA"]
    assert data.phased.tolist() == [True]


@pytest.mark.parametrize(
    ("chrom", "alt", "fields", "sample", "genotype", "phased"),
    [
        ("1", "T", "DP", "1", None, False),
        ("1", "T", "DP:GT", "9", None, False),
        ("1", "T", "GT", "0|.", None, False),
        ("1", "C,G", "GT", "2|1", "GC", True),
        ("MT", "T", "GT", "1", "T", False),
        ("1", "T,<NON_REF>", "GT", "1|0", "TA", True),
        ("1", "T,<NON_REF>", "GT", "1|2", None, False),
    ],
)
def test_vcf_genotypes(chrom, alt, fields, sample, genotype, phased):
    data = read_file(
        vcf_bytes(f"{chrom}\t101\trs1\tA\t{alt}\t.\t.\t.\t{fields}\t{sample}")
    )
    actual = data.frame.loc["rs1", "genotype"]
    if genotype is None:
        assert pd.isna(actual)
    else:
        assert actual == genotype
    assert data.phased.tolist() == [phased]


def test_vcf_rsid_filter_keeps_file_order_and_empty_metadata():
    content = vcf_bytes(
        "1\t101\tmarker3\tA\tT\t.\t.\t.\tGT\t0/1",
        "1\t102\t.\tA\tT\t.\t.\t.\tGT\t0/1",
        "1\t103\trs1\tA\tT\t.\t.\t.\tGT\t0/1",
        metadata=("##reference=GRCh38", "##detectedCompany=ExampleVendor"),
    )
    data = read_file(content, rsids=("rs1", "marker3"))
    assert data.frame.index.tolist() == ["marker3", "rs1"]
    empty = read_file(content, rsids={"rs99"})
    assert empty.frame.empty
    assert empty.phased.index.equals(empty.frame.index)
    assert (empty.source, empty.build, empty.build_original) == (
        ("ExampleVendor",),
        38,
        38,
    )
