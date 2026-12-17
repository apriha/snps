import os
import tempfile
from pathlib import Path
from unittest import TestCase

import numpy as np

from snps import SNPs
from snps.testing import SNPsTestMixin, create_simulated_snp_df
from tests.support import (
    FakeResources,
    chip_clusters_df,
    default_provider_as,
    low_quality_snps_df,
)
from tests.support import data as _data
from tests.support.cases import ReadCase, assert_matches_case, mixed_phase_snps
from tests.support.inputs import INPUTS, given_as, package


class BaseSNPsTestCase(SNPsTestMixin, TestCase):
    mixed_phase_snps = staticmethod(mixed_phase_snps)

    def simulate_snps(
        self,
        chrom="1",
        pos_start=1,
        pos_max=248140902,
        pos_step=100,
        genotype="AA",
        insert_nulls=True,
        null_snp_step=101,
        complement_genotype_one_chrom=False,
        complement_genotype_two_chroms=False,
        complement_snp_step=50,
    ):
        s = SNPs()
        s._build = 37
        s._snps = create_simulated_snp_df(
            chrom=chrom,
            pos_start=pos_start,
            pos_max=pos_max,
            pos_step=pos_step,
            pos_dtype=np.uint32,
            genotype=genotype,
            insert_nulls=insert_nulls,
            null_snp_step=null_snp_step,
            complement_genotype_one_allele=complement_genotype_one_chrom,
            complement_genotype_two_alleles=complement_genotype_two_chroms,
            complement_snp_step=complement_snp_step,
        )
        return s

    def load_assign_PAR_SNPs(self, path):
        """Load and assign PAR SNPs offline via the fixture-backed resource provider.

        Parameters
        ----------
        path : str

        Returns
        -------
        SNPs

        References
        ----------
        1. National Center for Biotechnology Information, Variation Services, RefSNP,
           https://api.ncbi.nlm.nih.gov/variation/v0/
        4. Sherry ST, Ward MH, Kholodov M, Baker J, Phan L, Smigielski EM, Sirotkin K.
           dbSNP: the NCBI database of genetic variation. Nucleic Acids Res. 2001 Jan 1;
           29(1):308-11.
        5. Database of Single Nucleotide Polymorphisms (dbSNP). Bethesda (MD): National Center
           for Biotechnology Information, National Library of Medicine. dbSNP accession:
           rs28736870, rs113313554, rs758419898, and rs113378274 (dbSNP Build ID: 151).
           Available from: http://www.ncbi.nlm.nih.gov/SNP/
        """
        # PAR lookups are served by the active (fixture-backed) default provider; do not
        # replace it here so callers can inject specific data (e.g., remap mappings).
        return SNPs(path, assign_par_snps=True, deduplicate_XY_chrom=False)

    def _get_test_assembly_mapping_data(self, source, target, strands, mappings):
        return _data.get_test_assembly_mapping_data(source, target, strands, mappings)

    def NCBI36_GRCh37(self):
        return _data.NCBI36_GRCh37()

    def GRCh37_NCBI36(self):
        return _data.GRCh37_NCBI36()

    def GRCh37_GRCh38(self):
        return _data.GRCh37_GRCh38()

    def GRCh37_GRCh38_PAR(self):
        return _data.GRCh37_GRCh38_PAR()

    def snps_NCBI36(self):
        return self.create_snp_df(
            rsid=["rs3094315", "rs2500347", "rsIndelTest", "rs11928389"],
            chrom=["1", "1", "1", "3"],
            pos=[742429, 143649677, 143649678, 50908372],
            genotype=["AA", np.nan, "ID", "AG"],
        )

    def snps_GRCh37(self):
        return self.create_snp_df(
            rsid=["rs3094315", "rs2500347", "rsIndelTest", "rs11928389"],
            chrom=["1", "1", "1", "3"],
            pos=[752566, 144938320, 144938321, 50927009],
            genotype=["AA", np.nan, "ID", "TC"],
        )

    def snps_GRCh38(self):
        return self.create_snp_df(
            rsid=["rs3094315", "rsIndelTest", "rs2500347", "rs11928389"],
            chrom=["1", "1", "1", "3"],
            pos=[817186, 148946168, 148946169, 50889578],
            genotype=["AA", "ID", np.nan, "TC"],
        )

    def snps_GRCh37_PAR(self):
        return self.create_snp_df(
            rsid=["rs28736870", "rs113378274", "rs113313554", "rs758419898"],
            chrom=["X", "X", "Y", "PAR"],
            pos=[220770, 91941056, 535258, 1],
            genotype=["AA", "AA", "AA", "AA"],
        )

    def snps_GRCh38_PAR(self):
        return self.create_snp_df(
            rsid=["rs28736870", "rs113378274", "rs113313554"],
            chrom=["X", "X", "Y"],
            pos=[304103, 92686057, 624523],
            genotype=["AA", "AA", "AA"],
        )

    def run_parsing_tests(
        self, file, source, phased=False, build=37, build_detected=False, snps_df=None
    ):
        """Assert what reading ``file`` gives, as each input kind and packaging."""
        case = ReadCase(
            os.path.basename(file),
            Path(file).read_bytes,
            source,
            self.generic_snps if snps_df is None else snps_df.copy,
            phased=phased,
            build=build,
            build_detected=build_detected,
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            for kind, packaging in INPUTS:
                directory = Path(tmpdir) / f"{kind}-{packaging}"
                with given_as(package(Path(file), packaging, directory), kind) as f:
                    assert_matches_case(SNPs(f), case)

    def get_low_quality_snps(self, pos=(104, 106, 1001), cluster="c1"):
        return low_quality_snps_df(pos=pos, cluster=cluster)

    def run_low_quality_snps_test(self, f, low_quality_snps, cluster="c1"):
        # Cluster detection runs the real overlap computation (no mocks) against these
        # chip clusters. The generic test SNPs are rs1-rs8 at positions 101-108.
        if cluster:
            # clusters overlap the SNPs, so `cluster` is detected
            chip_clusters = chip_clusters_df(tuple(range(101, 109)), cluster, 8)
        else:
            # clusters do not overlap the SNPs, so no cluster is detected
            chip_clusters = chip_clusters_df(tuple(range(1001, 1009)), "c1", 8)
        with default_provider_as(
            FakeResources(
                chip_clusters=chip_clusters, low_quality_snps=low_quality_snps
            )
        ):
            f()
