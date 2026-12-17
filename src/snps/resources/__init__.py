"""External resources: assembly mapping data, reference sequences and lookup tables.

References
----------
1. International Human Genome Sequencing Consortium. Initial sequencing and
   analysis of the human genome. Nature. 2001 Feb 15;409(6822):860-921.
   http://dx.doi.org/10.1038/35057062
2. hg19 (GRCh37): Hiram Clawson, Brooke Rhead, Pauline Fujita, Ann Zweig, Katrina
   Learned, Donna Karolchik and Robert Kuhn, https://genome.ucsc.edu/cgi-bin/hgGateway?db=hg19
3. Yates et. al. (doi:10.1093/bioinformatics/btu613),
   `<http://europepmc.org/search/?query=DOI:10.1093/bioinformatics/btu613>`_
4. Zerbino et. al. (doi.org/10.1093/nar/gkx1098), https://doi.org/10.1093/nar/gkx1098

"""

from __future__ import annotations

from snps.resources._protocol import (
    ChromosomeMapping,
    MappingBlock,
    MappingEndpoint,
    ResourceProvider,
)
from snps.resources._provider import Resources
from snps.resources._reference import ReferenceSequence

__all__ = [
    "ChromosomeMapping",
    "MappingBlock",
    "MappingEndpoint",
    "ReferenceSequence",
    "ResourceProvider",
    "Resources",
]
