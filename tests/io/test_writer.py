import os
import tempfile
from io import StringIO
from pathlib import Path

import numpy as np
import pytest

from snps import SNPs
from snps.io.readers import read_file
from tests import BaseSNPsTestCase
from tests.support import FakeResources
from tests.support.cases import generic_snps_vcf
from tests.support.data import GRCH37_MT_URL
from tests.support.files import write_fasta
from tests.support.inputs import vcf_bytes


class TestWriter(BaseSNPsTestCase):
    # Reference sequences for VCF output are served offline by the default
    # fixture-backed resource provider (the committed generic.fa for chrom "1").

    def run_writer_test(
        self, func_str, filename="", output_file="", expected_output="", **kwargs
    ):
        if func_str == "to_vcf":
            with tempfile.TemporaryDirectory() as tmpdir1:
                s = SNPs("tests/input/testvcf.vcf", output_dir=tmpdir1)

                output = os.path.join(tmpdir1, output_file)

                if not filename:
                    result = s.to_vcf(**kwargs)
                else:
                    result = s.to_vcf(filename, **kwargs)

                self.assertEqual(result, output)

                if expected_output:
                    # read result
                    with open(output, "r") as f:
                        actual = f.read()

                    # read expected result
                    with open(expected_output, "r") as f:
                        expected = f.read()

                    self.assertIn(expected, actual)

                # the generated VCF records the reference assembly in its contig lines,
                # so the build is detected when the output is re-parsed
                self.run_parsing_tests(
                    output, "vcf", snps_df=generic_snps_vcf(), build_detected=True
                )
        else:
            with tempfile.TemporaryDirectory() as tmpdir:
                snps = SNPs("tests/input/generic.csv", output_dir=tmpdir)
                dest = os.path.join(tmpdir, output_file)
                # https://stackoverflow.com/a/3071
                if not filename:
                    self.assertEqual(getattr(snps, func_str)(), dest)
                else:
                    self.assertEqual(getattr(snps, func_str)(filename), dest)
                self.run_parsing_tests(dest, "generic")

    def test_to_csv(self):
        self.run_writer_test("to_csv", output_file="generic_GRCh37.csv")

    def test_to_csv_filename(self):
        self.run_writer_test(
            "to_csv", filename="generic.csv", output_file="generic.csv"
        )

    def test_to_tsv(self):
        self.run_writer_test("to_tsv", output_file="generic_GRCh37.txt")

    def test_to_tsv_filename(self):
        self.run_writer_test(
            "to_tsv", filename="generic.txt", output_file="generic.txt"
        )

    def test_to_csv_preserves_detected_build(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            s = SNPs("tests/input/generic.csv", output_dir=tmpdir)
            s._data = s._data.__class__(
                s._snps,
                build=38,
                build_detected=True,
                build_original=38,
                source=s._data.source,
            )

            for writer in (s.to_csv, s.to_tsv):
                with self.subTest(writer=writer.__name__):
                    path = writer()
                    reloaded = SNPs(path)
                    self.assertEqual(reloaded.build, 38)
                    self.assertTrue(reloaded.build_detected)
                    self.assertEqual(reloaded.build_original, 38)

    def test_to_vcf(self):
        self.run_writer_test(
            "to_vcf",
            output_file="vcf_GRCh37.vcf",
            expected_output="tests/output/vcf_generic.vcf",
        )

    def test_to_vcf_filename(self):
        self.run_writer_test("to_vcf", filename="vcf.vcf", output_file="vcf.vcf")

    def test_to_vcf_chrom_prefix(self):
        self.run_writer_test(
            "to_vcf",
            output_file="vcf_GRCh37.vcf",
            expected_output="tests/output/vcf_chrom_prefix_chr.vcf",
            chrom_prefix="chr",
        )

    def test_vcf_chrom_prefix_keeps_autosomal_no_call_diploid(self):
        s = SNPs("tests/input/testvcf.vcf")
        with StringIO() as output:
            self.assertIs(s.to_vcf(output, chrom_prefix="chr[X]"), output)
            records = [
                line.rstrip().split("\t") for line in output if not line.startswith("#")
            ]
        missing = next(record for record in records if record[2] == "rs5")
        self.assertEqual(missing[0], "chr[X]1")
        self.assertEqual(missing[-1], "./.")

    def test_to_vcf_rejects_chromosome_with_every_call_outside_reference(self):
        s = SNPs("tests/input/testvcf.vcf")
        s._snps.loc[s._snps["genotype"].notna(), "pos"] = 118
        with StringIO() as output:
            with pytest.raises(
                ValueError, match="No callable VCF sites remain on chromosome 1"
            ):
                s.to_vcf(output)
            self.assertEqual(output.getvalue(), "")

    def test_save_snps_false_positive_build(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            snps = SNPs("tests/input/generic.csv", output_dir=tmpdir)
            output = os.path.join(tmpdir, "generic_GRCh37.txt")
            self.assertEqual(snps.to_tsv(), output)

            s = ""
            with open(output, "r") as f:
                for line in f.readlines():
                    if "snps v" in line:
                        s += "# Generated by snps v1.2.3.post85.dev0+gb386302, https://pypi.org/project/snps/\n"
                    else:
                        s += line

            with open(output, "w") as f:
                f.write(s)

            self.run_parsing_tests(output, "generic")

    def test_save_snps_vcf_false_positive_build(self):
        with tempfile.TemporaryDirectory() as tmpdir1:
            snps = SNPs("tests/input/testvcf.vcf", output_dir=tmpdir1)

            output = os.path.join(tmpdir1, "vcf_GRCh37.vcf")
            self.assertEqual(snps.to_vcf(), output)

            s = ""
            with open(output, "r") as f:
                for line in f.readlines():
                    if "snps v" in line:
                        s += '##source="vcf; snps v1.2.3.post85.dev0+gb386302; https://pypi.org/project/snps/"\n'
                    else:
                        s += line

            with open(output, "w") as f:
                f.write(s)

            self.run_parsing_tests(
                output, "vcf", snps_df=generic_snps_vcf(), build_detected=True
            )

    def test_save_snps_vcf_discrepant_pos(self):
        with tempfile.TemporaryDirectory() as tmpdir1:
            s = SNPs("tests/input/testvcf.vcf", output_dir=tmpdir1)

            output = os.path.join(tmpdir1, "vcf_GRCh37.vcf")

            # create discrepant SNPs by setting positions outside reference sequence
            s._snps.loc["rs1", "pos"] = 0
            s._snps.loc["rs17", "pos"] = 118

            # esnure this is the right type after manual tweaking
            s._snps = s._snps.astype({"pos": np.uint32})

            self.assertEqual(s.to_vcf(), output)

            self.assert_frame_equal_with_string_index(
                s.discrepant_vcf_position,
                self.create_snp_df(
                    rsid=["rs1", "rs17"],
                    chrom=["1", "1"],
                    pos=[0, 118],
                    genotype=["AA", np.nan],
                ),
                check_exact=True,
            )

            expected = generic_snps_vcf().drop(["rs1", "rs17"])
            self.run_parsing_tests(output, "vcf", snps_df=expected, build_detected=True)

    def test_save_snps_vcf_phased(self):
        with tempfile.TemporaryDirectory() as tmpdir1:
            # read phased data
            s = SNPs("tests/input/testvcf_phased.vcf", output_dir=tmpdir1)

            output = os.path.join(tmpdir1, "vcf_GRCh37.vcf")

            # save phased data to VCF
            self.assertEqual(s.to_vcf(), output)

            # read saved VCF
            self.run_parsing_tests(
                output,
                "vcf",
                snps_df=generic_snps_vcf(),
                phased=True,
                build_detected=True,
            )

    def test_to_vcf_mixed_phase(self):
        # each SNP is written with its own phase, and reads back unchanged
        samples = ["0|0", "1/1", "0|1", "1|0", "./.", "0/1", "1|2", "1/0", "1/0"]
        for deduplicate in (True, False):
            with (
                self.subTest(deduplicate=deduplicate),
                tempfile.TemporaryDirectory() as tmpdir,
            ):
                s = SNPs(
                    "tests/input/testvcf_mixed_phase.vcf",
                    output_dir=tmpdir,
                    deduplicate=deduplicate,
                )
                output = s.to_vcf()

                with open(output) as f:
                    rows = [line.split() for line in f if not line.startswith("#")]
                self.assertListEqual([row[-1] for row in rows], samples[: len(s)])

                self.assert_frame_equal_with_string_index(
                    SNPs(output, deduplicate=deduplicate)._snps,
                    s._snps,
                    check_exact=True,
                )

    def test_save_snps_phased(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            # read phased data
            s = SNPs("tests/input/testvcf_phased.vcf", output_dir=tmpdir)
            dest = os.path.join(tmpdir, "vcf_GRCh37.txt")
            # save phased data to TSV
            self.assertEqual(s.to_tsv(), dest)
            # read saved TSV
            self.run_parsing_tests(dest, "vcf", snps_df=generic_snps_vcf(), phased=True)

    def run_vcf_qc_test(
        self, expected_output, vcf_qc_only, vcf_qc_filter, cluster="c1"
    ):
        def f():
            with tempfile.TemporaryDirectory() as tmpdir1:
                s = SNPs("tests/input/generic.csv", output_dir=tmpdir1)

                output = os.path.join(tmpdir1, "generic_GRCh37.vcf")

                self.assertEqual(
                    s.to_vcf(
                        qc_only=vcf_qc_only,
                        qc_filter=vcf_qc_filter,
                    ),
                    output,
                )

                # read result
                with open(output, "r") as f:
                    actual = f.read()

                # read expected result
                with open(expected_output, "r") as f:
                    expected = f.read()

                self.assertIn(expected, actual)

                if not vcf_qc_filter or not cluster:
                    self.assertNotIn("##FILTER=<ID=lq", actual)

        self.run_low_quality_snps_test(f, self.get_low_quality_snps(), cluster=cluster)

    def run_vcf_indel_test(
        self, input_data, expected_output, output_includes_ins, output_includes_del
    ):
        with tempfile.TemporaryDirectory() as tmpdir1:
            s = SNPs(input_data.encode(), output_dir=tmpdir1)

            output = os.path.join(tmpdir1, "generic_GRCh37.vcf")

            self.assertEqual(s.to_vcf(), output)

            with open(output, "r") as f:
                actual = f.read()

            # Check if expected output is included
            self.assertIn(expected_output, actual)

            # Check for ALT headers
            if output_includes_ins:
                self.assertIn("##ALT=<ID=INS", actual)
            else:
                self.assertNotIn("##ALT=<ID=INS", actual)

            if output_includes_del:
                self.assertIn("##ALT=<ID=DEL", actual)
            else:
                self.assertNotIn("##ALT=<ID=DEL", actual)

    def test_save_vcf_qc_only_F_qc_filter_F(self):
        self.run_vcf_qc_test(
            "tests/output/vcf_qc/qc_only_F_qc_filter_F.vcf",
            vcf_qc_only=False,
            vcf_qc_filter=False,
        )

    def test_save_vcf_qc_only_F_qc_filter_T(self):
        self.run_vcf_qc_test(
            "tests/output/vcf_qc/qc_only_F_qc_filter_T.vcf",
            vcf_qc_only=False,
            vcf_qc_filter=True,
        )

    def test_save_vcf_qc_only_T_qc_filter_F(self):
        self.run_vcf_qc_test(
            "tests/output/vcf_qc/qc_only_T_qc_filter_F.vcf",
            vcf_qc_only=True,
            vcf_qc_filter=False,
        )

    def test_save_vcf_qc_only_T_qc_filter_T(self):
        self.run_vcf_qc_test(
            "tests/output/vcf_qc/qc_only_T_qc_filter_T.vcf",
            vcf_qc_only=True,
            vcf_qc_filter=True,
        )

    def test_save_vcf_no_cluster(self):
        self.run_vcf_qc_test(
            "tests/output/vcf_qc/qc_only_F_qc_filter_F.vcf",
            vcf_qc_only=False,
            vcf_qc_filter=False,
            cluster="",
        )
        self.run_vcf_qc_test(
            "tests/output/vcf_qc/qc_only_F_qc_filter_F.vcf",
            vcf_qc_only=False,
            vcf_qc_filter=True,
            cluster="",
        )
        self.run_vcf_qc_test(
            "tests/output/vcf_qc/qc_only_F_qc_filter_F.vcf",
            vcf_qc_only=True,
            vcf_qc_filter=False,
            cluster="",
        )
        self.run_vcf_qc_test(
            "tests/output/vcf_qc/qc_only_F_qc_filter_F.vcf",
            vcf_qc_only=True,
            vcf_qc_filter=True,
            cluster="",
        )

    def test_save_vcf_indels(self):
        test_cases = [
            {
                "input": """rsid,chromosome,position,genotype
rs1,1,101,II
""",
                "expected_output": """##ALT=<ID=INS,Description="Insertion of novel sequence relative to the reference">
##INFO=<ID=SVTYPE,Number=.,Type=String,Description="Type of structural variant: INS (Insertion), DEL (Deletion)">
##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise structural variation">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE
1\t101\trs1\tA\t<INS>\t.\t.\tSVTYPE=INS;IMPRECISE\tGT\t1/1
""",
                "output_includes_ins": True,
                "output_includes_del": False,
            },
            {
                "input": """rsid,chromosome,position,genotype
rs1,1,101,DD
""",
                "expected_output": """##ALT=<ID=DEL,Description="Deletion relative to the reference">
##INFO=<ID=SVTYPE,Number=.,Type=String,Description="Type of structural variant: INS (Insertion), DEL (Deletion)">
##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise structural variation">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE
1\t101\trs1\tA\t<DEL>\t.\t.\tSVTYPE=DEL;IMPRECISE\tGT\t1/1
""",
                "output_includes_ins": False,
                "output_includes_del": True,
            },
            {
                "input": """rsid,chromosome,position,genotype
rs1,1,101,ID
""",
                "expected_output": """##ALT=<ID=DEL,Description="Deletion relative to the reference">
##ALT=<ID=INS,Description="Insertion of novel sequence relative to the reference">
##INFO=<ID=SVTYPE,Number=.,Type=String,Description="Type of structural variant: INS (Insertion), DEL (Deletion)">
##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise structural variation">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE
1\t101\trs1\tA\t<DEL>,<INS>\t.\t.\tSVTYPE=DEL,INS;IMPRECISE\tGT\t2/1
""",
                "output_includes_ins": True,
                "output_includes_del": True,
            },
            {
                "input": """rsid,chromosome,position,genotype
rs1,1,101,DI
""",
                "expected_output": """##ALT=<ID=DEL,Description="Deletion relative to the reference">
##ALT=<ID=INS,Description="Insertion of novel sequence relative to the reference">
##INFO=<ID=SVTYPE,Number=.,Type=String,Description="Type of structural variant: INS (Insertion), DEL (Deletion)">
##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise structural variation">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE
1\t101\trs1\tA\t<DEL>,<INS>\t.\t.\tSVTYPE=DEL,INS;IMPRECISE\tGT\t1/2
""",
                "output_includes_ins": True,
                "output_includes_del": True,
            },
        ]

        for case in test_cases:
            with self.subTest(case=case):
                self.run_vcf_indel_test(
                    case["input"],
                    case["expected_output"],
                    case["output_includes_ins"],
                    case["output_includes_del"],
                )


class XYMTReferenceResources(FakeResources):
    """Synthetic GRCh37 FASTA for X, Y and the full mitochondrial length."""

    def _fetch(self, resource):
        path = Path(resource.name)
        if path.suffixes[-2:] != [".fa", ".gz"]:
            return super()._fetch(resource)
        chrom = path.name.split(".")[-3]
        if chrom not in {"X", "Y", "MT"}:
            return super()._fetch(resource)

        bases = b"A" * 16_569 if chrom == "MT" else b"N" * 100 + b"AAN"
        start, end = (101, 102) if chrom == "Y" else (1, len(bases))
        return write_fasta(
            self._cache_dir / path,
            f">synthetic chromosome:{chrom}:{start}:{end}".encode(),
            [bases],
        )


@pytest.mark.parametrize(
    ("x_call", "x_no_call", "x_genotype"),
    [("0", ".", "A"), ("1|0", "./.", "TA")],
)
def test_vcf_writes_one_copy_and_phased_calls_on_x_y_and_mt(
    tmp_path, x_call, x_no_call, x_genotype
):
    calls = {"X": (x_call, x_no_call), "Y": ("0", "."), "MT": ("1", ".")}
    records = [
        f"{chrom}\t{pos}\trs{chrom}{pos}\tA\tT\t.\t.\t.\tGT\t{gt}"
        for chrom, (call, _) in calls.items()
        for pos, gt in ((101, call), (102, "."))
    ]
    snps = SNPs(
        vcf_bytes(*records, metadata=("##reference=GRCh37",)),
        resources=XYMTReferenceResources(cache_dir=tmp_path),
    )
    with StringIO() as output:
        assert snps.to_vcf(output, chrom_prefix="chr") is output
        vcf = output.getvalue()

    mt = next(
        line for line in vcf.splitlines() if line.startswith("##contig=<ID=chrMT,")
    )
    assert f",URL={GRCH37_MT_URL},length=16569,assembly=B37," in mt
    rows = [line.split("\t") for line in vcf.splitlines() if not line.startswith("#")]
    assert [(row[0], row[1], row[3], row[-1]) for row in rows] == [
        (f"chr{chrom}", pos, "A", gt)
        for chrom, (call, no_call) in calls.items()
        for pos, gt in (("101", call), ("102", no_call))
    ]

    data = read_file(vcf.encode())
    assert data.build == 37
    assert data.build_detected
    assert data.frame["genotype"].dropna().tolist() == [x_genotype, "A", "T"]
    assert data.phased.tolist() == [x_call == "1|0", False, False, False, False, False]


@pytest.mark.parametrize(
    ("override", "alt"), [(None, "."), ("", ""), ("<UNAVAILABLE>", "<UNAVAILABLE>")]
)
def test_vcf_alt_unavailable_override(override, alt):
    snps = SNPs("tests/input/testvcf.vcf")
    with StringIO() as output:
        snps.to_vcf(output, alt_unavailable=override)
        vcf = output.getvalue()
    records = [
        line.split("\t") for line in vcf.splitlines() if not line.startswith("#")
    ]
    assert records[0][4] == alt
    assert records[0][-1] == "0/0"
    if override == "":
        data = read_file(vcf.encode())
        assert data.frame.loc["rs1", "genotype"] == "AA"


def test_vcf_indel_header_keeps_supported_record_with_shared_id():
    snps = SNPs(
        vcf_bytes(
            "1\t101\trs1\tA\t<DEL>\t.\t.\t.\tGT\t0/1",
            "scaffold\t101\trs1\tA\tT\t.\t.\t.\tGT\t0/1",
            metadata=("##reference=GRCh37",),
        ),
        deduplicate=False,
    )
    with StringIO() as output:
        snps.to_vcf(output)
        vcf = output.getvalue()

    assert '##ALT=<ID=DEL,Description="Deletion relative to the reference">' in vcf
    assert "##INFO=<ID=SVTYPE," in vcf
    assert "##INFO=<ID=IMPRECISE," in vcf
    assert [line for line in vcf.splitlines() if not line.startswith("#")] == [
        "1\t101\trs1\tA\t<DEL>\t.\t.\tSVTYPE=DEL;IMPRECISE\tGT\t0/1"
    ]


def test_to_vcf_uses_full_y_sequence_at_masked_ends(tmp_path: Path) -> None:
    input_bytes = vcf_bytes(
        "Y\t1\trs1\tA\tC\t.\t.\t.\tGT\t0",
        "Y\t101\trs2\tA\tC\t.\t.\t.\tGT\t0",
        "Y\t103\trs3\tA\tC\t.\t.\t.\tGT\t1",
        "Y\t104\trs4\tA\tC\t.\t.\t.\tGT\t1",
        metadata=("##reference=GRCh37",),
    )
    snps = SNPs(input_bytes, resources=XYMTReferenceResources(cache_dir=tmp_path))
    output = StringIO()

    snps.to_vcf(output)

    # The header spans only the two As. At both masked ends, REF is N and
    # the call is ALT (1). At 101 the A call matches REF (0). Y ends at 103.
    rows = [line for line in output.getvalue().splitlines() if not line.startswith("#")]
    assert rows == [
        "Y\t1\trs1\tN\tA\t.\t.\t.\tGT\t1",
        "Y\t101\trs2\tA\t.\t.\t.\t.\tGT\t0",
        "Y\t103\trs3\tN\tC\t.\t.\t.\tGT\t1",
    ]
    assert snps.discrepant_vcf_position.index.tolist() == ["rs4"]
