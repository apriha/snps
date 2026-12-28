"""Sex determination from normalized SNP data."""

from __future__ import annotations

from snps.data import Sex, SNPData, _heterozygous


def determine_sex(
    data: SNPData,
    *,
    heterozygous_x_threshold: float = 0.03,
    y_not_null_threshold: float = 0.3,
    chrom: str | None = "X",
    require_call: bool = True,
) -> Sex | None:
    """Apply the threshold rules in ``SNPs.determine_sex``.

    When ``require_call`` is true, skip chromosomes with no called genotypes.
    """
    if not data.valid or chrom not in ("X", "Y"):
        return None

    frame = data._frame
    genotypes = frame.loc[frame["chrom"] == chrom, "genotype"]
    if genotypes.empty:
        return None
    called = int(genotypes.count())
    if require_call and not called:
        return None

    if chrom == "X":
        fraction = int(_heterozygous(genotypes).sum()) / len(genotypes)
        return Sex.FEMALE if fraction > heterozygous_x_threshold else Sex.MALE
    fraction = called / len(genotypes)
    return Sex.MALE if fraction > y_not_null_threshold else Sex.FEMALE
