"""Client for NCBI Variation Services RefSNP snapshots."""

from __future__ import annotations

import logging
import re
from collections.abc import Mapping

from snps.build_constants import BUILD_ASSEMBLY_MAP
from snps.exceptions import ResourceError
from snps.resources._rest import RestClient

logger = logging.getLogger(__name__)
_SERVER = "https://api.ncbi.nlm.nih.gov"
_REFSNP_PATH = "/variation/v0/refsnp/"
_ASSEMBLY_BUILDS = {assembly: build for build, assembly in BUILD_ASSEMBLY_MAP.items()}


def _par_placements(
    snapshot: Mapping[str, object], rsid: str
) -> list[tuple[int, str, int]]:
    """Convert zero-based SPDI positions to one-based chromosome positions.

    References
    ----------
    1. Holmes JB et al. SPDI: data model for variants and applications at NCBI.
       Bioinformatics. 2020;36(6):1902–1907, section 2.1.
       https://doi.org/10.1093/bioinformatics/btz856
    """
    url = _SERVER + _REFSNP_PATH + rsid.removeprefix("rs")

    def invalid(field: str) -> ResourceError:
        return ResourceError(f"Invalid RefSNP {field} from {url}")

    match snapshot:
        case {"primary_snapshot_data": {"placements_with_allele": list(placements)}}:
            pass
        case _:
            raise invalid("primary_snapshot_data.placements_with_allele")

    result: list[tuple[int, str, int]] = []
    for placement in placements:
        match placement:
            case {"seq_id": str(accession)} if accession.strip():
                primary = re.fullmatch(r"NC_00002([34])\.[0-9]+", accession)
            case _:
                raise invalid("placement seq_id")
        if primary is None:
            continue
        match placement:
            case {"placement_annot": {"seq_id_traits_by_assembly": list(traits)}} if (
                traits
            ):
                pass
            case _:
                raise invalid("placement_annot.seq_id_traits_by_assembly")

        builds: set[int] = set()
        for trait in traits:
            match trait:
                case {"assembly_name": str(assembly)} if assembly.strip():
                    name, separator, suffix = assembly.partition(".")
                    build = _ASSEMBLY_BUILDS.get(name)
                    patch_pattern = r"p[0-9]+" if name != "NCBI36" else r"p?[0-9]+"
                    if build is not None and (
                        not separator or re.fullmatch(patch_pattern, suffix)
                    ):
                        builds.add(build)
                case _:
                    raise invalid("assembly_name")
        if not builds:
            continue

        match placement:
            case {"alleles": list(alleles)}:
                pass
            case _:
                raise invalid("placement alleles")
        chromosome = "X" if primary[1] == "3" else "Y"
        for allele in alleles:
            match allele:
                case {"allele": {"spdi": {"position": int(position)}}} if (
                    not isinstance(position, bool) and 0 <= position < 2**32 - 1
                ):
                    result.extend((build, chromosome, position + 1) for build in builds)
                case _:
                    raise invalid("allele.spdi.position")
    return result


class VariationClient:
    """Look up RefSNP snapshots through one rate-limited NCBI client."""

    def __init__(self) -> None:
        self._rest_client = RestClient(server=_SERVER, requests_per_second=1)

    def get_par_lookup(self, rsid: str) -> Mapping[str, object] | None:
        """Resolve a RefSNP snapshot for a PAR SNP."""
        seen: set[str] = set()
        while True:
            number = rsid.split("rs")[1]
            endpoint = _REFSNP_PATH + number
            if number in seen:
                raise ResourceError(f"RefSNP merge cycle at {_SERVER}{endpoint}")
            seen.add(number)

            snapshot = self._rest_client.get_json(endpoint)
            if "merged_snapshot_data" in snapshot:
                metadata = snapshot["merged_snapshot_data"]
                targets: object = (
                    metadata.get("merged_into") if isinstance(metadata, dict) else None
                )
                if (
                    not isinstance(targets, list)
                    or not targets
                    or not isinstance(targets[0], str)
                    or not targets[0].isascii()
                    or not targets[0].isdecimal()
                ):
                    raise ResourceError(
                        f"Invalid RefSNP merge target from {_SERVER}{endpoint}"
                    )
                merged_rsid = "rs" + targets[0]
                logger.info("SNP id %s has been merged into id %s", rsid, merged_rsid)
                rsid = merged_rsid
            elif "nosnppos_snapshot_data" in snapshot:
                logger.warning("Unable to look up SNP id %s", rsid)
                return None
            else:
                _par_placements(snapshot, rsid)
                return snapshot
