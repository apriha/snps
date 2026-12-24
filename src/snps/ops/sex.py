"""Sex determination from normalized SNP data."""

from __future__ import annotations

from snps.data import SNPData


def determine_sex(
    data: SNPData,
    *,
    heterozygous_x_snps_threshold: float = 0.03,
    y_snps_not_null_threshold: float = 0.3,
    chrom: str = "X",
) -> str:
    """Estimate sex from X heterozygosity or the Y call rate."""
    if not data.valid:
        return ""

    if chrom == "X":
        x_snps = data.get_count("X")
        if x_snps > 0:
            fraction = len(data.heterozygous("X")) / x_snps
            return "Female" if fraction > heterozygous_x_snps_threshold else "Male"
    elif chrom == "Y":
        y_snps = data.get_count("Y")
        if y_snps > 0:
            fraction = len(data.notnull("Y")) / y_snps
            return "Male" if fraction > y_snps_not_null_threshold else "Female"
    return ""
