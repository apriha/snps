import io
import logging
import os
import tempfile
import warnings

import numpy as np
import pandas as pd
import pytest

from snps import SNPs
from snps.io import get_empty_snps_dataframe
from tests import BaseSNPsTestCase
from tests.support import FakeResources, chip_clusters_df, default_provider_as


@pytest.mark.parametrize(
    "rsid, chromosome, position, genotype, expected_build",
    [
        pytest.param("rs368505753", "7", 116936359, "AA", 36, id="rs368505753-build36"),
        pytest.param("rs368505753", "7", 117149123, "AA", 37, id="rs368505753-build37"),
        pytest.param("rs368505753", "7", 117509069, "AA", 38, id="rs368505753-build38"),
        pytest.param("rs796569383", "Y", 20176860, "A", 36, id="rs796569383-build36"),
        pytest.param("rs796569383", "Y", 21717472, "A", 37, id="rs796569383-build37"),
        pytest.param("rs796569383", "Y", 19555586, "A", 38, id="rs796569383-build38"),
    ],
)
def test_single_build_marker(rsid, chromosome, position, genotype, expected_build):
    file_bytes = (
        "rsid,chromosome,position,genotype\n"
        f"{rsid},{chromosome},{position},{genotype}\n"
    ).encode("ascii")
    snps = SNPs(
        file_bytes,
        assign_par_snps=False,
        deduplicate_XY_chrom=False,
        deduplicate_MT_chrom=False,
    )

    assert snps.build == expected_build
    assert snps.build_detected is True


@pytest.mark.parametrize(
    "extra_rows, stored_build, inferred, summary",
    [
        (b"", 37, 0, "(GRCh37: 1, GRCh38: 1). Unable to determine the genome build."),
        (
            b"rs964481,X,27656823,AG\n",
            37,
            37,
            "(GRCh37: 2, GRCh38: 1). Inferred GRCh37.",
        ),
        (
            b"rs964481,X,27566744,AG\nrs11928389,3,50889578,CC\n",
            38,
            38,
            "(NCBI36: 1, GRCh37: 1, GRCh38: 2). Inferred GRCh38.",
        ),
    ],
    ids=["tie", "majority", "plurality"],
)
def test_build_detected_markers_disagree(
    extra_rows: bytes,
    stored_build: int,
    inferred: int,
    summary: str,
    caplog: pytest.LogCaptureFixture,
) -> None:
    snps = SNPs(
        b"rsid,chromosome,position,genotype\n"
        b"rs3094315,1,817186,AA\n"
        b"rs2500347,1,144938320,AC\n" + extra_rows
    )
    message = (
        f"Build markers disagree {summary} "
        "Verify the genome build before remapping or merging."
    )
    expected = [("snps.snps", logging.WARNING, message)]
    assert snps.build == stored_build
    assert snps.build_detected is (inferred != 0)
    assert caplog.record_tuples == expected

    caplog.clear()
    assert snps.detect_build() == inferred
    assert caplog.record_tuples == expected


def test_par_assignment_extends_chromosome_categories():
    snps = SNPs(
        b"rsid,chromosome,position,genotype\nrs28736870,PAR,220770,AG\n",
        assign_par_snps=False,
        resources=FakeResources(),
    )
    snps._snps["chrom"] = pd.Categorical(snps._snps["chrom"], categories=["PAR"])

    snps._assign_par_snps(["rs28736870"])

    assert snps.build == 37
    assert snps.build_detected
    assert snps.snps["chrom"].tolist() == ["X"]
    assert snps.snps["chrom"].cat.categories.tolist() == ["PAR", "X"]


class TestSnps(BaseSNPsTestCase):
    @staticmethod
    def empty_snps():
        return [SNPs(), SNPs(b""), SNPs("tests/input/empty.txt")]

    def test___len__(self):
        s = SNPs("tests/input/generic.csv")
        self.assertEqual(len(s), 8)

    def test___len__empty(self):
        for s in self.empty_snps():
            self.assertEqual(len(s), 0)

    def test___repr__snps(self):
        s = SNPs("tests/input/GRCh37.csv")
        self.assertEqual("SNPs('GRCh37.csv')", s.__repr__())

    def test___repr__snps_bytes(self):
        with open("tests/input/GRCh37.csv", "rb") as f:
            data = f.read()

        s = SNPs(data)
        self.assertEqual("SNPs(<bytes>)", s.__repr__())

    def test__lookup_build_with_snp_pos_None(self):
        snps = SNPs()
        snps._snps = self.create_snp_df(
            rsid=["rs3094315"], chrom=["1"], pos=[1], genotype=["AA"]
        )
        self.assertFalse(snps.detect_build())

    def test_assembly(self):
        s = SNPs("tests/input/GRCh38.csv")
        self.assertEqual(s.assembly, "GRCh38")

    def test_assembly_no_snps(self):
        for snps in self.empty_snps():
            self.assertFalse(snps.assembly)

    def test_build(self):
        s = SNPs("tests/input/NCBI36.csv")
        self.assertEqual(s.build, 36)
        self.assertEqual(s.assembly, "NCBI36")

    def test_build_detected_no_snps(self):
        for snps in self.empty_snps():
            self.assertFalse(snps.build_detected)

    def test_build_detected_PAR_snps(self):
        snps = self.load_assign_PAR_SNPs("tests/input/GRCh37_PAR.csv")
        self.assertEqual(snps.build, 37)
        self.assertTrue(snps.build_detected)
        self.assert_frame_equal_with_string_index(
            snps.snps, self.snps_GRCh37_PAR(), check_exact=True
        )

    def test_build_detected_duplicate_marker(self):
        data = (
            b"rsid,chromosome,position,genotype\n"
            b"rs3094315,1,817186,AG\n"
            b"rs3094315,1,752566,AA\n"
        )
        with self.assertNoLogs("snps.snps", level=logging.WARNING):
            raw = SNPs(data, deduplicate=False)
            self.assertEqual(raw.detect_build(), 0)
        self.assertEqual(raw.build, 37)
        self.assertFalse(raw.build_detected)
        self.assertEqual(len(raw), 2)

        with self.assertNoLogs("snps.snps", level=logging.WARNING):
            deduplicated = SNPs(data)
            self.assertEqual(deduplicated.detect_build(), 37)
        self.assertEqual(deduplicated.snps["pos"].tolist(), [752566])
        self.assertEqual(deduplicated.build, 37)
        self.assertTrue(deduplicated.build_detected)

    def test_build_no_snps(self):
        for snps in self.empty_snps():
            self.assertFalse(snps.build)

    def test_chromosomes(self):
        s = SNPs("tests/input/chromosomes.csv")
        self.assertListEqual(s.chromosomes, ["1", "2", "3", "5", "PAR", "MT"])

    def test_chromosomes_no_snps(self):
        for snps in self.empty_snps():
            self.assertFalse(snps.chromosomes)

    def test_chromosomes_summary(self):
        s = SNPs("tests/input/chromosomes.csv")
        self.assertEqual(s.chromosomes_summary, "1-3, 5, PAR, MT")

    def test_chromosomes_summary_no_snps(self):
        for snps in self.empty_snps():
            self.assertFalse(snps.chromosomes_summary)

    def test_deduplicate_false(self):
        snps = SNPs("tests/input/duplicate_rsids.csv", deduplicate=False)

        result = self.create_snp_df(
            rsid=["rs1", "rs1", "rs1"],
            chrom=["1", "1", "1"],
            pos=[101, 102, 103],
            genotype=["AA", "CC", "GG"],
        )
        self.assert_frame_equal_with_string_index(snps.snps, result, check_exact=True)

    def test_deduplicate_MT_chrom(self):
        snps = SNPs("tests/input/ancestry_mt.txt")

        result = self.create_snp_df(
            rsid=["rs1", "rs2"],
            chrom=["MT", "MT"],
            pos=[101, 102],
            genotype=["A", np.nan],
        )
        self.assert_frame_equal_with_string_index(snps.snps, result, check_exact=True)

        heterozygous_MT_snps = self.create_snp_df(
            rsid=["rs3"], chrom=["MT"], pos=[103], genotype=["GC"]
        )
        self.assert_frame_equal_with_string_index(
            snps.heterozygous_MT, heterozygous_MT_snps, check_exact=True
        )

    def test_deduplicate_MT_chrom_false(self):
        snps = SNPs("tests/input/ancestry_mt.txt", deduplicate_MT_chrom=False)

        result = self.create_snp_df(
            rsid=["rs1", "rs2", "rs3"],
            chrom=["MT", "MT", "MT"],
            pos=[101, 102, 103],
            genotype=["AA", np.nan, "GC"],
        )
        self.assert_frame_equal_with_string_index(snps.snps, result, check_exact=True)

    def test_duplicate_rsids(self):
        snps = SNPs("tests/input/duplicate_rsids.csv")
        result = self.create_snp_df(
            rsid=["rs1"], chrom=["1"], pos=[101], genotype=["AA"]
        )
        duplicate = self.create_snp_df(
            rsid=["rs1", "rs1"], chrom=["1", "1"], pos=[102, 103], genotype=["CC", "GG"]
        )
        self.assert_frame_equal_with_string_index(snps.snps, result, check_exact=True)
        self.assert_frame_equal_with_string_index(
            snps.duplicate, duplicate, check_exact=True
        )

    def test_empty_dataframe(self):
        for snps in self.empty_snps():
            self.assertListEqual(
                list(snps.snps.columns.values), ["chrom", "pos", "genotype"]
            )
            self.assertEqual(snps.snps.index.name, "rsid")

    def test_assembly_None(self):
        snps = SNPs()
        self.assertFalse(snps.assembly)

    def test_summary(self):
        s = SNPs("tests/input/GRCh38.csv")
        self.assertDictEqual(
            s.summary,
            {
                "source": "generic",
                "assembly": "GRCh38",
                "build": 38,
                "build_detected": True,
                "count": 4,
                "chromosomes": "1, 3",
                "sex": "",
            },
        )

    def test_summary_no_snps(self):
        for snps in self.empty_snps():
            self.assertDictEqual(snps.summary, {})

    def test_heterozygous(self):
        s = SNPs("tests/input/generic.csv")
        self.assert_frame_equal_with_string_index(
            s.heterozygous(),
            self.create_snp_df(
                rsid=["rs6", "rs7", "rs8"],
                chrom=["1", "1", "1"],
                pos=[106, 107, 108],
                genotype=["GC", "TC", "AT"],
            ),
            check_exact=True,
        )

    def test_homozygous(self):
        s = SNPs("tests/input/generic.csv")
        self.assert_frame_equal_with_string_index(
            s.homozygous(),
            self.create_snp_df(
                rsid=["rs1", "rs2", "rs3", "rs4"],
                chrom=["1", "1", "1", "1"],
                pos=[101, 102, 103, 104],
                genotype=["AA", "CC", "GG", "TT"],
            ),
            check_exact=True,
        )

    def test_homozygous_chrom(self):
        s = SNPs("tests/input/generic.csv")
        self.assert_frame_equal_with_string_index(
            s.homozygous("1"),
            self.create_snp_df(
                rsid=["rs1", "rs2", "rs3", "rs4"],
                chrom=["1", "1", "1", "1"],
                pos=[101, 102, 103, 104],
                genotype=["AA", "CC", "GG", "TT"],
            ),
            check_exact=True,
        )

    def test_valid_False(self):
        for snps in self.empty_snps():
            self.assertFalse(snps.valid)

    def test_valid_True(self):
        s = SNPs("tests/input/generic.csv")
        self.assertTrue(s.valid)

    def test_notnull(self):
        s = SNPs("tests/input/generic.csv")
        snps = self.generic_snps().drop("rs5")
        self.assert_frame_equal_with_string_index(s.notnull(), snps, check_exact=True)

    def test_only_detect_source(self):
        s = SNPs("tests/input/generic.csv", only_detect_source=True)
        self.assertEqual(s.source, "generic")
        self.assertEqual(s.count, 0)

    def _run_remap_test(self, f, mappings):
        with default_provider_as(FakeResources(assembly_mapping_data=mappings)):
            f()

    def test_remap_36_to_37(self):
        def f():
            s = SNPs("tests/input/NCBI36.csv")
            chromosomes_remapped, chromosomes_not_remapped = s.remap(37)
            self.assertEqual(s.build, 37)
            self.assertEqual(s.assembly, "GRCh37")
            self.assertEqual(len(chromosomes_remapped), 2)
            self.assertEqual(len(chromosomes_not_remapped), 0)
            self.assert_frame_equal_with_string_index(
                s.snps, self.snps_GRCh37(), check_exact=True
            )

        self._run_remap_test(f, self.NCBI36_GRCh37())

    def test_remap_36_to_37_multiprocessing(self):
        def f():
            s = SNPs("tests/input/NCBI36.csv", parallelize=True)
            chromosomes_remapped, chromosomes_not_remapped = s.remap(37)
            self.assertEqual(s.build, 37)
            self.assertEqual(s.assembly, "GRCh37")
            self.assertEqual(len(chromosomes_remapped), 2)
            self.assertEqual(len(chromosomes_not_remapped), 0)
            self.assert_frame_equal_with_string_index(
                s.snps, self.snps_GRCh37(), check_exact=True
            )

        self._run_remap_test(f, self.NCBI36_GRCh37())

    def test_remap_37_to_36(self):
        def f():
            s = SNPs("tests/input/GRCh37.csv")
            chromosomes_remapped, chromosomes_not_remapped = s.remap(36)
            self.assertEqual(s.build, 36)
            self.assertEqual(s.assembly, "NCBI36")
            self.assertEqual(len(chromosomes_remapped), 2)
            self.assertEqual(len(chromosomes_not_remapped), 0)
            self.assert_frame_equal_with_string_index(
                s.snps, self.snps_NCBI36(), check_exact=True
            )

        self._run_remap_test(f, self.GRCh37_NCBI36())

    def test_remap_37_to_38(self):
        def f():
            s = SNPs("tests/input/GRCh37.csv")
            chromosomes_remapped, chromosomes_not_remapped = s.remap(38)
            self.assertEqual(s.build, 38)
            self.assertEqual(s.assembly, "GRCh38")
            self.assertEqual(len(chromosomes_remapped), 2)
            self.assertEqual(len(chromosomes_not_remapped), 0)
            self.assert_frame_equal_with_string_index(
                s.snps, self.snps_GRCh38(), check_exact=True
            )

        self._run_remap_test(f, self.GRCh37_GRCh38())

    def test_phased(self):
        def phased(genotype, flags):
            s = SNPs()
            s._snps = self.create_snp_df(
                rsid=[f"rs{i}" for i in range(len(genotype))],
                chrom=["1"] * len(genotype),
                pos=list(range(1, len(genotype) + 1)),
                genotype=genotype,
            ).assign(phased=flags)
            return s.phased

        # every called SNP is phased
        self.assertTrue(phased(["AC", "GT"], [True, True]))
        self.assertTrue(phased(["AC", np.nan], [True, False]))
        # a called SNP is unphased
        self.assertFalse(phased(["AC", "GT"], [True, False]))
        # no SNP is called
        self.assertFalse(phased([np.nan], [True]))
        self.assertFalse(SNPs().phased)

    def test_remap_phase(self):
        # on the minus strand, positions reverse and each allele is complemented in
        # place, so phased genotypes keep their allele order
        mappings = {
            "1": {
                "mappings": [
                    {
                        "original": {
                            "seq_region_name": "1",
                            "strand": 1,
                            "start": 101,
                            "end": 109,
                            "assembly": "GRCh37",
                        },
                        "mapped": {
                            "seq_region_name": "1",
                            "strand": -1,
                            "start": 1001,
                            "end": 1009,
                            "assembly": "GRCh38",
                        },
                    }
                ]
            }
        }

        def f():
            s = SNPs("tests/input/testvcf_mixed_phase.vcf")
            s.remap(38)
            expected = self.create_snp_df(
                rsid=["rs8", "rs7", "rs6", "rs5", "rs4", "rs3", "rs2", "rs1"],
                chrom=["1"] * 8,
                pos=list(range(1002, 1010)),
                genotype=["AT", "GA", "CG", np.nan, "AG", "CA", "GG", "TT"],
            ).assign(phased=[False, True, False, False, True, True, False, True])
            self.assert_frame_equal_with_string_index(
                s._snps, expected, check_exact=True
            )

        self._run_remap_test(f, mappings)

    def test_remap_37_to_38_with_PAR_SNP(self):
        def f():
            s = self.load_assign_PAR_SNPs("tests/input/GRCh37_PAR.csv")
            self.assertEqual(s.count, 4)
            chromosomes_remapped, chromosomes_not_remapped = s.remap(38)
            self.assertEqual(s.build, 38)
            self.assertEqual(s.assembly, "GRCh38")
            self.assertEqual(chromosomes_remapped, ["X"])
            self.assertEqual(chromosomes_not_remapped, ["PAR"])
            self.assertEqual(s.count, 3)
            self.assert_frame_equal_with_string_index(
                s.snps, self.snps_GRCh38_PAR(), check_exact=True
            )

        self._run_remap_test(f, self.GRCh37_GRCh38_PAR())

    def test_remap_37_to_37(self):
        s = SNPs("tests/input/GRCh37.csv")
        chromosomes_remapped, chromosomes_not_remapped = s.remap(37)
        self.assertEqual(s.build, 37)
        self.assertEqual(s.assembly, "GRCh37")
        self.assertEqual(len(chromosomes_remapped), 0)
        self.assertEqual(len(chromosomes_not_remapped), 2)
        self.assert_frame_equal_with_string_index(
            s.snps, self.snps_GRCh37(), check_exact=True
        )

    def test_remap_invalid_assembly(self):
        s = SNPs("tests/input/GRCh37.csv")
        chromosomes_remapped, chromosomes_not_remapped = s.remap(-1)
        self.assertEqual(s.build, 37)
        self.assertEqual(s.assembly, "GRCh37")
        self.assertEqual(len(chromosomes_remapped), 0)
        self.assertEqual(len(chromosomes_not_remapped), 2)

    def test_remap_no_snps(self):
        s = SNPs()
        chromosomes_remapped, chromosomes_not_remapped = s.remap(38)
        self.assertFalse(s.build)
        self.assertEqual(len(chromosomes_remapped), 0)
        self.assertEqual(len(chromosomes_not_remapped), 0)

    def test_save_buffer(self):
        s = SNPs("tests/input/generic.csv")
        out = io.StringIO()
        s.to_tsv(out)
        self.assertTrue(out.read().startswith("# Generated by snps"))

    def test_save_buffer_binary(self):
        s = SNPs("tests/input/generic.csv")
        out = io.BytesIO()
        s.to_tsv(out)
        self.assertTrue(out.read().startswith(b"# Generated by snps"))

    def test_save_no_snps(self):
        s = SNPs()
        self.assertFalse(s.to_tsv())

    def test_save_no_snps_vcf(self):
        s = SNPs()
        self.assertFalse(s.to_vcf())

    def test_save_source(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            s = SNPs("tests/input/GRCh38.csv", output_dir=tmpdir)
            dest = os.path.join(tmpdir, "generic_GRCh38.txt")
            self.assertEqual(s.to_tsv(), dest)
            snps = SNPs(dest)
            self.assertEqual(snps.build, 38)
            self.assertTrue(snps.build_detected)
            self.assertEqual(snps.source, "generic")
            self.assertListEqual(snps._source, ["generic"])
            self.assert_frame_equal_with_string_index(
                snps.snps, self.snps_GRCh38(), check_exact=True
            )

    def test_sex_Female_X_chrom(self):
        s = self.simulate_snps(
            chrom="X", pos_start=1, pos_max=155270560, pos_step=10000, genotype="AC"
        )
        self.assertEqual(s.sex, "Female")

    def test_sex_Female_Y_chrom(self):
        s = self.simulate_snps(
            chrom="Y", pos_start=1, pos_max=59373566, pos_step=10000, null_snp_step=1
        )
        self.assertEqual(s.sex, "Female")

    def test_sex_Male_X_chrom(self):
        s = self.simulate_snps(
            chrom="X", pos_start=1, pos_max=155270560, pos_step=10000, genotype="AA"
        )
        self.assertEqual(s.count, 15528)
        s._deduplicate_XY_chrom()
        self.assertEqual(s.count, 15528)
        self.assertEqual(len(s.discrepant_XY), 0)
        self.assertEqual(s.sex, "Male")

    def test_sex_Male_X_chrom_discrepant_XY(self):
        s = self.simulate_snps(
            chrom="X", pos_start=1, pos_max=155270560, pos_step=10000, genotype="AA"
        )
        self.assertEqual(s.count, 15528)
        s._snps.loc["rs8001", "genotype"] = "AC"
        s._deduplicate_XY_chrom()
        self.assertEqual(s.count, 15527)
        result = self.create_snp_df(
            rsid=["rs8001"], chrom=["X"], pos=[80000001], genotype=["AC"]
        )
        self.assert_frame_equal_with_string_index(
            s.discrepant_XY, result, check_exact=True
        )
        self.assertEqual(s.sex, "Male")

    def test_sex_Male_Y_chrom(self):
        s = self.simulate_snps(chrom="Y", pos_start=1, pos_max=59373566, pos_step=10000)
        self.assertEqual(s.sex, "Male")

    def test_sex_not_determined(self):
        s = self.simulate_snps(
            chrom="1", pos_start=1, pos_max=249250621, pos_step=10000
        )
        self.assertEqual(s.sex, "")

    def test_sex_no_snps(self):
        for snps in self.empty_snps():
            self.assertFalse(snps.sex)

    def test_source(self):
        s = SNPs("tests/input/generic.csv")
        self.assertEqual(s.source, "generic")
        self.assertEqual(s._source, ["generic"])

    def test_source_no_snps(self):
        for snps in self.empty_snps():
            self.assertFalse(snps.source)

    def test_count(self):
        s = SNPs("tests/input/NCBI36.csv")
        self.assertEqual(s.count, 4)

    def test_count_no_snps(self):
        for snps in self.empty_snps():
            self.assertEqual(snps.count, 0)
            self.assertTrue(snps.snps.empty)

    def _get_chip_clusters(self, pos=tuple(range(101, 109)), cluster="c1", length=8):
        return chip_clusters_df(pos=pos, cluster=cluster, length=length)

    def run_cluster_test(self, f, chip_clusters):
        with default_provider_as(FakeResources(chip_clusters=chip_clusters)):
            f()

    def test_cluster(self):
        def f():
            s = SNPs("tests/input/23andme.txt")
            self.assertEqual(s.cluster, "c1")

        self.run_cluster_test(f, self._get_chip_clusters())

    def test_chip(self):
        def f():
            s = SNPs("tests/input/23andme.txt")
            self.assertEqual(s.chip, "HTS iSelect HD")

        self.run_cluster_test(f, self._get_chip_clusters())

    def test_chip_version(self):
        def f():
            s = SNPs("tests/input/23andme.txt")
            self.assertEqual(s.chip_version, "v4")

        self.run_cluster_test(f, self._get_chip_clusters())

    def test_chip_version_na(self):
        def f():
            s = SNPs("tests/input/myheritage.csv")
            self.assertEqual(s.cluster, "c3")
            self.assertEqual(s.chip_version, "")

        self.run_cluster_test(f, self._get_chip_clusters(cluster="c3"))

    def test_compute_cluster_overlap_set_property_values(self):
        def f():
            s = SNPs("tests/input/23andme.txt")
            s.compute_cluster_overlap()
            self.assertEqual(s.cluster, "c1")
            self.assertEqual(s.chip, "HTS iSelect HD")
            self.assertEqual(s.chip_version, "v4")

        self.run_cluster_test(f, self._get_chip_clusters())

    def test_compute_cluster_overlap_threshold_not_met(self):
        def f():
            s = SNPs("tests/input/23andme.txt")
            self.assertEqual(s.cluster, "")

        self.run_cluster_test(f, self._get_chip_clusters(pos=tuple(range(104, 112))))

    def test_compute_cluster_overlap_source_warning(self):
        def f():
            s = SNPs("tests/input/generic.csv")
            self.assertEqual(s.cluster, "c1")

        with self.assertLogs(level=logging.WARN) as cm:
            self.run_cluster_test(f, self._get_chip_clusters())

        self.assertIn(
            "Detected SNPs data source not found in cluster's company composition",
            cm.output[0],
        )

    def test_compute_cluster_overlap_remap(self):
        def f():
            s = SNPs("tests/input/23andme.txt")
            # drop SNPs not currently remapped by test mapping data
            s._snps = s._snps.drop(["rs4", "rs5", "rs6", "rs7", "rs8"])
            s._build = 36  # manually set build 36
            self.assertEqual(s.cluster, "c1")
            self.assertEqual(s.build, 36)  # ensure copy gets remapped

        with default_provider_as(
            FakeResources(
                chip_clusters=self._get_chip_clusters(
                    pos=tuple(range(101, 104)), length=3
                ),
                assembly_mapping_data=self._get_test_assembly_mapping_data(
                    "NCBI36",
                    "GRCh37",
                    [1] * 8,
                    [101, 101, 102, 102, 103, 103, 0, 0],
                ),
            )
        ):
            f()

    def test_snps_qc(self):
        def f():
            s = SNPs("tests/input/generic.csv")
            # identify quality controlled SNPs
            self.assert_frame_equal_with_string_index(
                s.snps_qc, self.generic_snps().drop(["rs4", "rs6"])
            )
            # return already identified quality controlled SNPs (test branch)
            self.assert_frame_equal_with_string_index(
                s.snps_qc, self.generic_snps().drop(["rs4", "rs6"])
            )

        self.run_low_quality_snps_test(f, self.get_low_quality_snps())

    def test_low_quality(self):
        def f():
            s = SNPs("tests/input/generic.csv")
            # identify low quality SNPs
            self.assert_frame_equal_with_string_index(
                s.low_quality, self.generic_snps().loc[["rs4", "rs6"]]
            )
            # return already identified low quality SNPs (test branch)
            self.assert_frame_equal_with_string_index(
                s.low_quality, self.generic_snps().loc[["rs4", "rs6"]]
            )

        self.run_low_quality_snps_test(f, self.get_low_quality_snps())

    def test_snps_qc_low_quality_no_cluster(self):
        def f():
            s = SNPs("tests/input/generic.csv")
            self.assert_frame_equal_with_string_index(s.snps_qc, self.generic_snps())
            self.assertEqual(len(s.low_quality), 0)

        self.run_low_quality_snps_test(f, self.get_low_quality_snps(), cluster="")

    def test_identify_low_quality_snps_remap(self):
        def f():
            s = SNPs("tests/input/generic.csv")
            # drop SNPs not currently remapped by test mapping data
            s._snps = s._snps.drop(["rs4", "rs5", "rs6", "rs7", "rs8"])
            s._build = 36  # manually set build 36
            s.identify_low_quality_snps()
            self.assert_frame_equal_with_string_index(
                s.snps_qc, self.generic_snps().loc[["rs1", "rs3"]]
            )
            self.assert_frame_equal_with_string_index(
                s.low_quality, self.generic_snps().loc[["rs2"]]
            )
            self.assertEqual(s.build, 36)  # ensure copy gets remapped

        # cluster detection runs on the remapped (build 37) SNPs rs1-rs3 at positions
        # 101-103, so the injected chip clusters match those positions to yield "c1".
        with default_provider_as(
            FakeResources(
                chip_clusters=self._get_chip_clusters(
                    pos=tuple(range(101, 104)), length=3
                ),
                assembly_mapping_data=self._get_test_assembly_mapping_data(
                    "NCBI36",
                    "GRCh37",
                    [1] * 8,
                    [101, 101, 102, 102, 103, 103, 0, 0],
                ),
                low_quality_snps=self.get_low_quality_snps(pos=(102, 1001)),
            )
        ):
            f()


class TestSNPsMerge(TestSnps):
    def assert_results(self, results, expected_results):
        self.assertEqual(len(results), len(expected_results))

        for i, result in enumerate(results):
            expected_result = expected_results[i]

            self.assertListEqual(
                [
                    "common_rsids",
                    "discrepant_genotype_rsids",
                    "discrepant_position_rsids",
                    "merged",
                ],
                sorted(list(result.keys())),
            )

            if "merged" in expected_result:
                if expected_result["merged"]:
                    self.assertTrue(result["merged"])
                else:
                    self.assertFalse(result["merged"])
            else:
                self.assertFalse(result["merged"])

            for key in [
                "common_rsids",
                "discrepant_position_rsids",
                "discrepant_genotype_rsids",
            ]:
                if key in expected_result:
                    pd.testing.assert_index_equal(
                        result[key],
                        expected_result[key],
                        check_exact=True,
                        check_names=True,
                    )
                else:
                    self.assertTrue(result[key].empty)
                    self.assertEqual(result[key].name, "rsid")

    def test_source_snps(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            s = SNPs("tests/input/GRCh37.csv", output_dir=tmpdir)
            self.assertEqual(s.source, "generic")
            results = s.merge((SNPs("tests/input/23andme.txt"),))
            self.assertEqual(s.source, "generic, 23andMe")
            self.assertListEqual(s._source, ["generic", "23andMe"])
            dest = os.path.join(tmpdir, "generic__23andMe_GRCh37.txt")
            self.assertEqual(s.to_tsv(), dest)
            s = SNPs(dest)
            self.assertEqual(s.source, "generic, 23andMe")
            self.assertListEqual(s._source, ["generic", "23andMe"])
            self.assert_frame_equal_with_string_index(s.snps, s.snps, check_exact=True)
            self.assert_results(results, [{"merged": True}])

    def test_merge_list(self):
        s = SNPs()
        results = s.merge(
            [SNPs("tests/input/GRCh37.csv"), SNPs("tests/input/GRCh37.csv")]
        )
        self.assert_frame_equal_with_string_index(
            s.snps, self.snps_GRCh37(), check_exact=True
        )
        self.assertEqual(s.source, "generic, generic")
        self.assertListEqual(s._source, ["generic", "generic"])
        self.assert_results(
            results,
            [
                {"merged": True},
                {
                    "merged": True,
                    "common_rsids": pd.Index(
                        ["rs3094315", "rs2500347", "rsIndelTest", "rs11928389"],
                        name="rsid",
                    ),
                },
            ],
        )

    def test_merge_inputs_source_unchanged(self):
        s1 = SNPs("tests/input/GRCh37.csv")
        s2 = SNPs("tests/input/23andme.txt")
        s = SNPs()
        s.merge([s1, s2])
        self.assertEqual(s.source, "generic, 23andMe")
        self.assertEqual(s1.source, "generic")
        self.assertEqual(s2.source, "23andMe")

    def test_sort_merged_input_unchanged(self):
        s1 = SNPs("tests/input/GRCh37.csv")
        chrom_dtype = s1.snps["chrom"].dtype
        s = SNPs()
        s.merge([s1])
        s.sort()
        self.assertEqual(s1.snps["chrom"].dtype, chrom_dtype)
        self.assert_frame_equal_with_string_index(
            s1.snps, self.snps_GRCh37(), check_exact=True
        )

    def test_merge_remapping(self):
        def f():
            s = SNPs("tests/input/NCBI36.csv")
            results = s.merge([SNPs("tests/input/GRCh37.csv")])
            self.assertEqual(len(s.discrepant_merge_positions), 0)
            self.assertEqual(len(s.discrepant_merge_genotypes), 0)
            self.assert_frame_equal_with_string_index(
                s.snps, self.snps_NCBI36(), check_exact=True
            )
            self.assert_results(
                results,
                [
                    {
                        "merged": True,
                        "common_rsids": pd.Index(
                            ["rs3094315", "rs2500347", "rsIndelTest", "rs11928389"],
                            name="rsid",
                        ),
                    }
                ],
            )

        self._run_remap_test(f, self.GRCh37_NCBI36())

    def test_merge_remap_false(self):
        s = SNPs("tests/input/NCBI36.csv")
        results = s.merge([SNPs("tests/input/GRCh37.csv")], remap=False)
        self.assertEqual(len(s.discrepant_merge_positions), 4)
        pd.testing.assert_index_equal(
            s.discrepant_merge_positions.index,
            results[0]["discrepant_position_rsids"],
            check_exact=True,
            check_names=True,
        )
        self.assertEqual(len(s.discrepant_merge_genotypes), 1)
        pd.testing.assert_index_equal(
            s.discrepant_merge_genotypes.index,
            results[0]["discrepant_genotype_rsids"],
            check_exact=True,
            check_names=True,
        )
        self.assertEqual(len(s.discrepant_merge_positions_genotypes), 4)
        pd.testing.assert_index_equal(
            s.discrepant_merge_positions_genotypes.index,
            results[0]["discrepant_position_rsids"],
            check_exact=True,
            check_names=True,
        )
        expected = self.snps_NCBI36()
        expected.loc["rs11928389", "genotype"] = (
            np.nan
        )  # discrepant genotype is set to null / NA
        self.assert_frame_equal_with_string_index(s.snps, expected, check_exact=True)
        self.assert_results(
            results,
            [
                {
                    "merged": True,
                    "common_rsids": pd.Index(
                        ["rs3094315", "rs2500347", "rsIndelTest", "rs11928389"],
                        name="rsid",
                    ),
                    "discrepant_position_rsids": pd.Index(
                        ["rs3094315", "rs2500347", "rsIndelTest", "rs11928389"],
                        name="rsid",
                    ),
                    "discrepant_genotype_rsids": pd.Index(["rs11928389"], name="rsid"),
                }
            ],
        )

    def test_merge_phased(self):
        s1 = SNPs("tests/input/generic.csv")
        s2 = SNPs("tests/input/generic.csv")
        s1._phased = True
        s2._phased = True

        results = s1.merge([s2])
        self.assertTrue(s1.phased)
        self.assert_frame_equal_with_string_index(
            s1.snps, self.generic_snps(), check_exact=True
        )
        self.assert_results(
            results,
            [
                {
                    "merged": True,
                    "common_rsids": pd.Index(
                        ["rs1", "rs2", "rs3", "rs4", "rs5", "rs6", "rs7", "rs8"],
                        name="rsid",
                    ),
                }
            ],
        )

    def test_merge_unphased(self):
        s1 = SNPs("tests/input/generic.csv")
        s2 = SNPs("tests/input/generic.csv")
        s1._phased = True

        results = s1.merge([s2])
        self.assertFalse(s1.phased)
        self.assert_frame_equal_with_string_index(
            s1.snps, self.generic_snps(), check_exact=True
        )
        self.assert_results(
            results,
            [
                {
                    "merged": True,
                    "common_rsids": pd.Index(
                        ["rs1", "rs2", "rs3", "rs4", "rs5", "rs6", "rs7", "rs8"],
                        name="rsid",
                    ),
                }
            ],
        )

    def test_merge_phase(self):
        # an added SNP keeps its phase; a SNP in both inputs keeps its genotype and
        # stays phased only if it is phased in both
        unphased = SNPs(
            b"rsid,chromosome,position,genotype\nrs4,1,104,CT\nrs100,1,110,AG\n"
        )
        phased = SNPs(
            b"##fileformat=VCFv4.1\n"
            b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
            b"1\t101\trs1\tA\t.\t.\t.\t.\tGT\t0|0\n"
            b"1\t111\trs101\tG\tT\t.\t.\t.\tGT\t1|0\n"
        )
        s = SNPs()
        s.merge(
            [
                SNPs("tests/input/testvcf_mixed_phase.vcf", deduplicate=False),
                unphased,
                phased,
            ]
        )

        expected = pd.concat(
            [
                self.mixed_phase_snps(deduplicate=False),
                self.create_snp_df(
                    rsid=["rs100", "rs101"],
                    chrom=["1", "1"],
                    pos=[110, 111],
                    genotype=["AG", "TG"],
                ).assign(phased=[False, True]),
            ]
        )
        expected.loc["rs4", "phased"] = False
        self.assert_frame_equal_with_string_index(s._snps, expected, check_exact=True)
        self.assertFalse(s.phased)

    def test_merge_phase_follows_calls(self):
        # a no-call neither clears nor gives phase, and the rows of an rsid repeated in
        # the added data keep their own phase
        header = (
            b"##fileformat=VCFv4.1\n"
            b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        )
        s = SNPs(
            header + b"1\t101\trs1\tA\tC\t.\t.\t.\tGT\t0|1\n"
            b"1\t102\trs2\tA\tC\t.\t.\t.\tGT\t./.\n"
        )
        added = SNPs(
            header + b"1\t101\trs1\tA\tC\t.\t.\t.\tGT\t./.\n"
            b"1\t102\trs2\tA\tC\t.\t.\t.\tGT\t1|0\n"
            b"1\t103\trs3\tG\tT\t.\t.\t.\tGT\t0|1\n"
            b"1\t104\trs3\tC\tA\t.\t.\t.\tGT\t0/1\n",
            deduplicate=False,
        )
        s.merge([added])

        expected = self.create_snp_df(
            rsid=["rs1", "rs2", "rs3", "rs3"],
            chrom=["1"] * 4,
            pos=[101, 102, 103, 104],
            genotype=["AC", "CA", "GT", "CA"],
        ).assign(phased=[True, True, True, False])
        self.assert_frame_equal_with_string_index(s._snps, expected, check_exact=True)

    def test_merge_no_calls_unphased(self):
        header = (
            b"##fileformat=VCFv4.1\n"
            b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        )

        # a genotype set to null as discrepant is no longer phased
        s = SNPs(
            header + b"1\t101\trs1\tA\tC\t.\t.\t.\tGT\t0|1\n"
            b"1\t102\trs2\tA\tC\t.\t.\t.\tGT\t0|0\n"
        )
        s.merge(
            [
                SNPs(
                    header + b"1\t101\trs1\tG\tT\t.\t.\t.\tGT\t0|1\n"
                    b"1\t102\trs2\tA\tC\t.\t.\t.\tGT\t0|0\n"
                )
            ]
        )
        expected = self.create_snp_df(
            rsid=["rs1", "rs2"],
            chrom=["1", "1"],
            pos=[101, 102],
            genotype=[np.nan, "AA"],
        ).assign(phased=[False, True])
        self.assert_frame_equal_with_string_index(s._snps, expected, check_exact=True)

        # a no-call stays unphased when the merged chromosome adds nothing
        s = SNPs(
            header + b"1\t101\trs1\tA\tC\t.\t.\t.\tGT\t0|1\n"
            b"1\t102\trs2\tA\tC\t.\t.\t.\tGT\t./.\n"
        )
        s.merge([SNPs(header + b"2\t101\trs3\tA\tC\t.\t.\t.\tGT\t0|1\n")], chrom="1")
        expected = self.create_snp_df(
            rsid=["rs1", "rs2"],
            chrom=["1", "1"],
            pos=[101, 102],
            genotype=["AC", np.nan],
        ).assign(phased=[True, False])
        self.assert_frame_equal_with_string_index(s._snps, expected, check_exact=True)

    def test_merge_non_existent_file(self):
        s = SNPs()
        results = s.merge(
            [SNPs("tests/input/non_existent_file.csv"), SNPs("tests/input/GRCh37.csv")]
        )
        self.assert_frame_equal_with_string_index(
            s.snps, self.snps_GRCh37(), check_exact=True
        )
        self.assert_results(results, [{}, {"merged": True}])

    def test_merge_invalid_file(self):
        s = SNPs()
        results = s.merge(
            [SNPs("tests/input/GRCh37.csv"), SNPs("tests/input/empty.txt")]
        )
        self.assert_frame_equal_with_string_index(
            s.snps, self.snps_GRCh37(), check_exact=True
        )
        self.assert_results(results, [{"merged": True}, {}])

    def test_merge_exceed_discrepant_positions_threshold(self):
        s1 = SNPs("tests/input/generic.csv")
        s2 = SNPs("tests/input/generic.csv")
        s2._snps.loc["rs1", "pos"] = 100

        results = s1.merge([s2], discrepant_positions_threshold=0)
        self.assertEqual(len(s1.discrepant_merge_positions), 0)
        self.assertEqual(len(s1.discrepant_merge_genotypes), 0)
        self.assertEqual(len(s1.discrepant_merge_positions_genotypes), 0)
        self.assert_frame_equal_with_string_index(
            s1.snps, self.generic_snps(), check_exact=True
        )
        self.assert_results(results, [{}])

    def test_merge_exceed_discrepant_genotypes_threshold(self):
        s1 = SNPs("tests/input/generic.csv")
        s2 = SNPs("tests/input/generic.csv")
        s2._snps.loc["rs1", "genotype"] = "CC"

        results = s1.merge([s2], discrepant_genotypes_threshold=0)
        self.assertEqual(len(s1.discrepant_merge_positions), 0)
        self.assertEqual(len(s1.discrepant_merge_genotypes), 0)
        self.assertEqual(len(s1.discrepant_merge_positions_genotypes), 0)
        self.assert_frame_equal_with_string_index(
            s1.snps, self.generic_snps(), check_exact=True
        )
        self.assert_results(results, [{}])

    def test_merging_files_discrepant_snps(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            dest1 = os.path.join(tmpdir, "discrepant_snps1.csv")
            dest2 = os.path.join(tmpdir, "discrepant_snps2.csv")

            df = pd.read_csv(
                "tests/input/discrepant_snps.csv",
                skiprows=1,
                na_values="--",
                names=[
                    "rsid",
                    "chrom",
                    "pos_file1",
                    "pos_file2",
                    "genotype_file1",
                    "genotype_file2",
                    "discrepant_position",
                    "discrepant_genotype",
                    "expected_position",
                    "expected_genotype",
                ],
                index_col=0,
                dtype={
                    "chrom": object,
                    "pos_file1": np.uint32,
                    "pos_file2": np.uint32,
                    "discrepant_position": bool,
                    "discrepant_genotype": bool,
                    "expected_position": np.uint32,
                },
            )

            df1 = df[["chrom", "pos_file1", "genotype_file1"]]
            df2 = df[["chrom", "pos_file2", "genotype_file2"]]

            df1.to_csv(
                dest1, na_rep="--", header=["chromosome", "position", "genotype"]
            )

            df2.to_csv(
                dest2, na_rep="--", header=["chromosome", "position", "genotype"]
            )

            s = SNPs()
            s.merge([SNPs(dest1), SNPs(dest2)])

            expected = df[
                [
                    "chrom",
                    "discrepant_position",
                    "discrepant_genotype",
                    "expected_position",
                    "expected_genotype",
                ]
            ]
            expected = expected.rename(
                columns={"expected_position": "pos", "expected_genotype": "genotype"}
            )
            expected_snps = SNPs()
            expected_snps._snps = expected
            expected_snps.sort()
            expected = expected_snps._snps

            pd.testing.assert_index_equal(
                s.discrepant_merge_positions.index,
                expected.loc[expected["discrepant_position"]].index,
            )

            pd.testing.assert_index_equal(
                s.discrepant_merge_genotypes.index,
                expected.loc[expected["discrepant_genotype"]].index,
            )

            pd.testing.assert_series_equal(s.snps["pos"], expected["pos"])
            self.assert_series_equal_with_string_dtype(
                s.snps["genotype"], expected["genotype"]
            )

    def test_appending_dfs(self):
        s = SNPs()
        s._snps = self.create_snp_df(
            rsid=["rs1"], chrom=["1"], pos=[1], genotype=["AA"]
        )
        s._duplicate = self.create_snp_df(
            rsid=["rs1"], chrom=["1"], pos=[1], genotype=["AA"]
        )
        s._discrepant_XY = self.create_snp_df(
            rsid=["rs1"], chrom=["1"], pos=[1], genotype=["AA"]
        )
        s.merge([s])
        df = self.create_snp_df(
            rsid=["rs1", "rs1"], chrom=["1", "1"], pos=[1, 1], genotype=["AA", "AA"]
        )
        self.assert_frame_equal_with_string_index(s.duplicate, df, check_exact=True)
        self.assert_frame_equal_with_string_index(s.discrepant_XY, df, check_exact=True)
        self.assert_frame_equal_with_string_index(
            s.heterozygous_MT, get_empty_snps_dataframe(), check_exact=True
        )
        self.assert_frame_equal_with_string_index(
            s.discrepant_vcf_position, get_empty_snps_dataframe(), check_exact=True
        )

    def test_merge_chrom(self):
        s1 = SNPs("tests/input/generic.csv")
        df = pd.concat(
            [
                s1.snps,
                self.create_snp_df(
                    rsid=["rs100", "rs101", "rs102", "rs103"],
                    chrom=["Y", "Y", "Y", "Y"],
                    pos=[100, 101, 102, 103],
                    genotype=["A", np.nan, "A", "A"],
                ),
            ]
        )
        s1._snps = df.copy()
        s2 = SNPs()
        s2._build = 37
        s2._snps = df.copy()

        # set values for chrom that will be ignored (that would otherwise result in
        # identification of discrepant SNPs or updating genotype)
        s2._snps.loc["rs3", "pos"] = 1003  # discrepant position
        s2._snps.loc["rs4", "genotype"] = "AA"  # discrepant genotype
        s2._snps.loc["rs5", "genotype"] = "AA"

        # set values for chrom to be merged
        s2._snps.loc["rs100", "genotype"] = "T"  # discrepant genotype
        s2._snps.loc["rs101", "genotype"] = "A"
        s2._snps.loc["rs102", "pos"] = 1002  # discrepant position

        # set expected values for merge result
        df.loc["rs100", "genotype"] = np.nan  # discrepant genotype sets to np.nan
        df.loc["rs101", "genotype"] = "A"  # updates np.nan

        results = s1.merge([s2], chrom="Y")

        self.assert_frame_equal_with_string_index(s1.snps, df, check_exact=True)

        self.assert_results(
            results,
            [
                {
                    "merged": True,
                    "common_rsids": pd.Index(
                        ["rs100", "rs101", "rs102", "rs103"], name="rsid"
                    ),
                    "discrepant_position_rsids": pd.Index(["rs102"], name="rsid"),
                    "discrepant_genotype_rsids": pd.Index(["rs100"], name="rsid"),
                }
            ],
        )

        self.assertEqual(len(s1.discrepant_merge_positions), 1)
        self.assertEqual(len(s1.discrepant_merge_genotypes), 1)


class TestDeprecatedMethods(TestSnps):
    def run_deprecated_test(self, f, msg):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            f()
            self.assertEqual(len(w), 1)
            self.assertTrue(issubclass(w[-1].category, DeprecationWarning))
            self.assertEqual(str(w[-1].message), msg)

    def test_sort_snps(self):
        def f():
            s = SNPs("tests/input/generic.csv")
            s.sort_snps()

        self.run_deprecated_test(f, "This method has been renamed to `sort`.")

    def test_remap_snps(self):
        def f1():
            def f2():
                s = SNPs("tests/input/NCBI36.csv")
                chromosomes_remapped, chromosomes_not_remapped = s.remap_snps(37)
                self.assertEqual(s.build, 37)
                self.assertEqual(s.assembly, "GRCh37")
                self.assertEqual(len(chromosomes_remapped), 2)
                self.assertEqual(len(chromosomes_not_remapped), 0)
                self.assert_frame_equal_with_string_index(
                    s.snps, self.snps_GRCh37(), check_exact=True
                )

            self._run_remap_test(f2, self.NCBI36_GRCh37())

        self.run_deprecated_test(f1, "This method has been renamed to `remap`.")

    def test_save_snps(self):
        def f():
            with tempfile.TemporaryDirectory() as tmpdir:
                snps = SNPs("tests/input/generic.csv", output_dir=tmpdir)
                dest = os.path.join(tmpdir, "generic_GRCh37.csv")
                self.assertEqual(
                    snps.save_snps(sep=","),
                    dest,
                )
                self.run_parsing_tests(dest, "generic")

        self.run_deprecated_test(
            f,
            "Method `save_snps` has been replaced by `to_csv`, `to_tsv`, and `to_vcf`.",
        )

    def test_save(self):
        def f():
            with tempfile.TemporaryDirectory() as tmpdir:
                snps = SNPs("tests/input/generic.csv", output_dir=tmpdir)
                dest = os.path.join(tmpdir, "generic_GRCh37.csv")
                self.assertEqual(
                    snps.save(sep=","),
                    dest,
                )
                self.run_parsing_tests(dest, "generic")

        self.run_deprecated_test(
            f, "Method `save` has been replaced by `to_csv`, `to_tsv`, and `to_vcf`."
        )

    def test_snp_count(self):
        def f():
            s = SNPs("tests/input/NCBI36.csv")
            self.assertEqual(s.snp_count, 4)

        self.run_deprecated_test(f, "This property has been renamed to `count`.")

    def test_get_snp_count(self):
        def f():
            s = SNPs("tests/input/NCBI36.csv")
            self.assertEqual(s.get_snp_count(), 4)

        self.run_deprecated_test(f, "This method has been renamed to `get_count`.")

    def test_not_null_snps(self):
        def f():
            s = SNPs("tests/input/generic.csv")
            snps = self.generic_snps().drop("rs5")
            self.assert_frame_equal_with_string_index(
                s.not_null_snps(), snps, check_exact=True
            )

        self.run_deprecated_test(f, "This method has been renamed to `notnull`.")

    def test_get_summary(self):
        def f():
            s = SNPs("tests/input/GRCh38.csv")
            self.assertDictEqual(
                s.get_summary(),
                {
                    "source": "generic",
                    "assembly": "GRCh38",
                    "build": 38,
                    "build_detected": True,
                    "count": 4,
                    "chromosomes": "1, 3",
                    "sex": "",
                },
            )

        self.run_deprecated_test(
            f, "This method has been renamed to `summary` and is now a property."
        )

    def test_get_assembly(self):
        def f():
            s = SNPs("tests/input/GRCh38.csv")
            self.assertEqual(s.get_assembly(), "GRCh38")

        self.run_deprecated_test(f, "See the `assembly` property.")

    def test_get_chromosomes(self):
        def f():
            s = SNPs("tests/input/chromosomes.csv")
            self.assertListEqual(s.get_chromosomes(), ["1", "2", "3", "5", "PAR", "MT"])

        self.run_deprecated_test(f, "See the `chromosomes` property.")

    def test_get_chromosomes_summary(self):
        def f():
            s = SNPs("tests/input/chromosomes.csv")
            self.assertEqual(s.get_chromosomes_summary(), "1-3, 5, PAR, MT")

        self.run_deprecated_test(f, "See the `chromosomes_summary` property.")

    def test_duplicate_snps(self):
        def f():
            snps = SNPs("tests/input/duplicate_rsids.csv")
            result = self.create_snp_df(
                rsid=["rs1"], chrom=["1"], pos=[101], genotype=["AA"]
            )
            duplicate = self.create_snp_df(
                rsid=["rs1", "rs1"],
                chrom=["1", "1"],
                pos=[102, 103],
                genotype=["CC", "GG"],
            )
            self.assert_frame_equal_with_string_index(
                snps.snps, result, check_exact=True
            )
            self.assert_frame_equal_with_string_index(
                snps.duplicate_snps, duplicate, check_exact=True
            )

        self.run_deprecated_test(f, "This property has been renamed to `duplicate`.")

    def test_discrepant_XY_snps(self):
        def f():
            s = self.simulate_snps(
                chrom="X", pos_start=1, pos_max=155270560, pos_step=10000, genotype="AA"
            )
            self.assertEqual(s.count, 15528)
            s._snps.loc["rs8001", "genotype"] = "AC"
            s._deduplicate_XY_chrom()
            self.assertEqual(s.count, 15527)
            result = self.create_snp_df(
                rsid=["rs8001"], chrom=["X"], pos=[80000001], genotype=["AC"]
            )
            self.assert_frame_equal_with_string_index(
                s.discrepant_XY_snps, result, check_exact=True
            )
            self.assertEqual(s.sex, "Male")

        self.run_deprecated_test(
            f, "This property has been renamed to `discrepant_XY`."
        )

    def test_heterozygous_MT_snps(self):
        def f():
            snps = SNPs("tests/input/ancestry_mt.txt")

            result = self.create_snp_df(
                rsid=["rs1", "rs2"],
                chrom=["MT", "MT"],
                pos=[101, 102],
                genotype=["A", np.nan],
            )
            self.assert_frame_equal_with_string_index(
                snps.snps, result, check_exact=True
            )

            heterozygous_MT_snps = self.create_snp_df(
                rsid=["rs3"], chrom=["MT"], pos=[103], genotype=["GC"]
            )
            self.assert_frame_equal_with_string_index(
                snps.heterozygous_MT_snps, heterozygous_MT_snps, check_exact=True
            )

        self.run_deprecated_test(
            f, "This property has been renamed to `heterozygous_MT`."
        )

    def test_heterozygous_snps(self):
        def f():
            s = SNPs("tests/input/generic.csv")
            self.assert_frame_equal_with_string_index(
                s.heterozygous_snps(),
                self.create_snp_df(
                    rsid=["rs6", "rs7", "rs8"],
                    chrom=["1", "1", "1"],
                    pos=[106, 107, 108],
                    genotype=["GC", "TC", "AT"],
                ),
                check_exact=True,
            )

        self.run_deprecated_test(f, "This method has been renamed to `heterozygous`.")

    def test_homozygous_snps(self):
        def f():
            s = SNPs("tests/input/generic.csv")
            self.assert_frame_equal_with_string_index(
                s.homozygous_snps(),
                self.create_snp_df(
                    rsid=["rs1", "rs2", "rs3", "rs4"],
                    chrom=["1", "1", "1", "1"],
                    pos=[101, 102, 103, 104],
                    genotype=["AA", "CC", "GG", "TT"],
                ),
                check_exact=True,
            )

        self.run_deprecated_test(f, "This method has been renamed to `homozygous`.")

    def test_discrepant_positions(self):
        def f():
            s = SNPs("tests/input/NCBI36.csv")
            results = s.merge([SNPs("tests/input/GRCh37.csv")], remap=False)
            df = s.discrepant_positions
            self.assertEqual(len(df), 4)
            pd.testing.assert_index_equal(
                df.index,
                results[0]["discrepant_position_rsids"],
                check_exact=True,
                check_names=True,
            )

        self.run_deprecated_test(
            f, "This property has been renamed to `discrepant_merge_positions`."
        )

    def test_discrepant_genotypes(self):
        def f():
            s = SNPs("tests/input/NCBI36.csv")
            results = s.merge([SNPs("tests/input/GRCh37.csv")], remap=False)
            df = s.discrepant_genotypes
            self.assertEqual(len(df), 1)
            pd.testing.assert_index_equal(
                df.index,
                results[0]["discrepant_genotype_rsids"],
                check_exact=True,
                check_names=True,
            )

        self.run_deprecated_test(
            f, "This property has been renamed to `discrepant_merge_genotypes`."
        )

    def test_discrepant_snps(self):
        def f():
            s = SNPs("tests/input/NCBI36.csv")
            results = s.merge([SNPs("tests/input/GRCh37.csv")], remap=False)
            df = s.discrepant_snps
            self.assertEqual(len(df), 4)
            pd.testing.assert_index_equal(
                df.index,
                results[0]["discrepant_position_rsids"],
                check_exact=True,
                check_names=True,
            )

        self.run_deprecated_test(
            f,
            "This property has been renamed to `discrepant_merge_positions_genotypes`.",
        )

    def test_is_valid(self):
        def f():
            s = SNPs("tests/input/generic.csv")
            self.assertTrue(s.is_valid())

        self.run_deprecated_test(
            f, "This method has been renamed to `valid` and is now a property."
        )
