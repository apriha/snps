"""Class for writing SNPs."""

import warnings

import pandas as pd

import snps
from snps.io import get_empty_snps_dataframe
from snps.io.vcf.writer import Options, render
from snps.utils import clean_str, get_utc_now, save_df_as_csv


class Writer:
    """Class for writing SNPs to files."""

    def __init__(
        self,
        snps=None,
        filename="",
        vcf=False,
        atomic=True,
        vcf_alt_unavailable=".",
        vcf_chrom_prefix="",
        vcf_qc_only=False,
        vcf_qc_filter=False,
        **kwargs,
    ):
        """Initialize a `Writer`.

        Parameters
        ----------
        snps : SNPs
            SNPs to save to file or write to buffer
        filename : str or buffer
            filename for file to save or buffer to write to
        vcf : bool
            flag to save file as VCF
        atomic : bool
            atomically write output to a file on local filesystem
        vcf_alt_unavailable : str
            representation of VCF ALT allele when ALT is not able to be determined
        vcf_chrom_prefix : str
            prefix for chromosomes in VCF CHROM column
        vcf_qc_only : bool
            for VCF, output only SNPs that pass quality control
        vcf_qc_filter : bool
            for VCF, populate VCF FILTER column based on quality control results
        **kwargs
            additional parameters to `pandas.DataFrame.to_csv`
        """
        self._snps = snps
        self._filename = filename
        self._vcf = vcf
        self._atomic = atomic
        self._vcf_alt_unavailable = vcf_alt_unavailable
        self._vcf_chrom_prefix = vcf_chrom_prefix
        self._vcf_qc_only = vcf_qc_only
        self._vcf_qc_filter = vcf_qc_filter
        self._kwargs = kwargs

    def write(self):
        """Write SNPs to file or buffer.

        Returns
        -------
        str
            path to file in output directory if SNPs were saved, else empty str
        discrepant_vcf_position : pd.DataFrame
            SNPs with discrepant positions discovered while saving VCF
        """
        if self._vcf:
            return self._write_vcf()
        else:
            return (self._write_csv(),)

    @classmethod
    def write_file(
        cls,
        snps=None,
        filename="",
        vcf=False,
        atomic=True,
        vcf_alt_unavailable=".",
        vcf_qc_only=False,
        vcf_qc_filter=False,
        **kwargs,
    ):
        warnings.warn(
            "This method will be removed in a future release.", DeprecationWarning
        )
        w = cls(
            snps=snps,
            filename=filename,
            vcf=vcf,
            atomic=atomic,
            vcf_alt_unavailable=vcf_alt_unavailable,
            vcf_qc_only=vcf_qc_only,
            vcf_qc_filter=vcf_qc_filter,
            **kwargs,
        )
        return w.write()

    def _write_csv(self):
        """Write SNPs to a CSV file.

        Returns
        -------
        str
            path to file in output directory if SNPs were saved, else empty str
        """
        filename = self._filename
        if not filename:
            ext = ".txt"

            if "sep" in self._kwargs and self._kwargs["sep"] == ",":
                ext = ".csv"

            filename = f"{clean_str(self._snps.source)}_{self._snps.assembly}{ext}"

        comment = [
            f"# Source(s): {self._snps.source}",
            f"# Build: {self._snps.build}",
            f"# Build Detected: {self._snps.build_detected}",
            f"# Phased: {self._snps.phased}",
            f"# SNPs: {self._snps.count}",
            f"# Chromosomes: {self._snps.chromosomes_summary}",
        ]
        if "header" in self._kwargs:
            if isinstance(self._kwargs["header"], bool):
                if self._kwargs["header"]:
                    self._kwargs["header"] = ["chromosome", "position", "genotype"]
        else:
            self._kwargs["header"] = ["chromosome", "position", "genotype"]

        return save_df_as_csv(
            self._snps.snps,
            self._snps._output_dir,
            filename,
            comment="\n".join(comment) + "\n",
            atomic=self._atomic,
            **self._kwargs,
        )

    def _write_vcf(self):
        """Write SNPs to VCF and return the destination and position discrepancies."""
        filename = self._filename
        if not filename:
            filename = f"{clean_str(self._snps.source)}_{self._snps.assembly}.vcf"

        qc_enabled = self._vcf_qc_only or self._vcf_qc_filter
        options = Options(
            alt_unavailable=(
                "." if pd.isna(self._vcf_alt_unavailable) else self._vcf_alt_unavailable
            ),
            chrom_prefix=self._vcf_chrom_prefix,
            qc_only=self._vcf_qc_only,
            qc_filter=self._vcf_qc_filter,
            source=self._snps.source,
            sex=self._snps.determine_sex(),
            chip=self._snps.chip if qc_enabled else "",
            chip_version=self._snps.chip_version if qc_enabled else "",
            cluster=self._snps.cluster if qc_enabled else "",
        )
        low_quality = (
            self._snps.low_quality if qc_enabled else get_empty_snps_dataframe()
        )
        comment, records, discrepancies = render(
            self._snps._data,
            options,
            self._snps._resources,
            low_quality.index,
            self._snps._parallelizer,
            version=snps.__version__,
            date=get_utc_now().strftime("%Y%m%d"),
        )
        return (
            save_df_as_csv(
                records,
                self._snps._output_dir,
                filename,
                comment=comment,
                prepend_info=False,
                header=False,
                index=False,
                na_rep=".",
                sep="\t",
            ),
            discrepancies,
        )
