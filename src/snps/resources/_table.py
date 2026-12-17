"""Files downloaded into the resource cache, with their checksums and loaders."""

from __future__ import annotations

import os
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Generic, TypeVar

import numpy as np
import pandas as pd

from snps.constants import REFERENCE_SEQUENCE_CHROMS
from snps.resources._reference import ReferenceSequence

T_co = TypeVar("T_co", covariant=True)


@dataclass(frozen=True, slots=True)
class Resource(Generic[T_co]):
    """File downloaded into the resource cache, and how to load it.

    Attributes
    ----------
    name : str
        path of the file under the cache directory, ``/``-separated
    url : str
        https URL of the file
    known_hash : str
        SHA-256 hash of the file, as ``sha256:<hex>``
    load : callable
        returns the resource, given the path of the cached file
    """

    name: str
    url: str
    known_hash: str
    load: Callable[[Path], T_co]


def _split_loci(loci: pd.Series[str]) -> pd.DataFrame:
    """Return the ``chrom`` and ``pos`` columns of ``chrom:pos`` loci."""
    df = loci.str.split(":", expand=True)
    df = df.rename({0: "chrom", 1: "pos"}, axis=1)
    df["pos"] = df.pos.astype(np.uint32)
    df["chrom"] = df.chrom.astype(pd.CategoricalDtype(ordered=False))
    return df


def _load_chip_clusters(path: Path) -> pd.DataFrame:
    dtype: dict[str, type[object] | pd.CategoricalDtype] = {
        "locus": object,
        "clusters": pd.CategoricalDtype(ordered=False),
    }
    df = pd.read_csv(path, sep="\t", names=["locus", "clusters"], dtype=dtype)
    clusters = df.clusters
    df = _split_loci(df.locus)
    df["clusters"] = clusters
    return df


def _load_low_quality_snps(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", names=["cluster", "loci"])
    df = df.assign(locus=df["loci"].str.split(",")).explode("locus", ignore_index=True)
    cluster = df["cluster"].astype(pd.CategoricalDtype(ordered=False))
    df = _split_loci(df["locus"])
    df["cluster"] = cluster
    return df


def _load_dbsnp_151_37_reverse(path: Path) -> pd.DataFrame:
    return pd.read_csv(
        path,
        sep=" ",
        header=None,
        names=(
            "dbsnp151revrsid",
            "dbsnp151freqa",
            "dbsnp151freqt",
            "dbsnp151freqc",
            "dbsnp151freqg",
        ),
        dtype={
            "dbsnp151revrsid": "string",
            "dbsnp151freqa": "double",
            "dbsnp151freqt": "double",
            "dbsnp151freqc": "double",
            "dbsnp151freqg": "double",
        },
        engine="c",
        comment="#",
    )


def _load_gsa_rsid_map(path: Path) -> pd.DataFrame:
    return pd.read_csv(
        path,
        sep=r"\s+",
        header=0,
        names=("gsaname_rsid", "gsarsid"),
        dtype={"gsaname_rsid": "string", "gsarsid": "string"},
        engine="c",
    )


def _load_gsa_chrpos_map(path: Path) -> pd.DataFrame:
    return pd.read_csv(
        path,
        sep=r"\s+",
        header=0,
        names=("gsaname_chrpos", "gsachr", "gsapos", "gsacm"),
        dtype={
            "gsaname_chrpos": "string",
            "gsachr": "category",
            "gsapos": "uint32",
            "gsacm": "double",
        },
        engine="c",
    )


CHIP_CLUSTERS = Resource(
    name="chip_clusters.tsv.gz",
    url="https://zenodo.org/records/5047472/files/the_list.tsv.gz",
    known_hash="sha256:0339edfa663bd1b84c98fda02c808095294d36ff41db78ae3d7586ece6f5e24b",
    load=_load_chip_clusters,
)
LOW_QUALITY_SNPS = Resource(
    name="low_quality_snps.tsv.gz",
    url="https://zenodo.org/records/5047472/files/badalleles.tsv.gz",
    known_hash="sha256:608fabe1d341aa530eff8acdc81766a9f40776fd2119776fc1a3f5a6a1d4f47a",
    load=_load_low_quality_snps,
)
DBSNP_151_37_REVERSE = Resource(
    name="dbsnp_151_37_reverse.txt.gz",
    url="https://sano-public.s3.eu-west-2.amazonaws.com/dbsnp151.b37.snps_reverse.txt.gz",
    known_hash="sha256:52b386ef774c464c21fb0330c4f6868b700ba7d50cdb5783f14f571c13faf71e",
    load=_load_dbsnp_151_37_reverse,
)
GSA_RSID_MAP = Resource(
    name="gsa_rsid_map.txt.gz",
    url="https://sano-public.s3.eu-west-2.amazonaws.com/gsa_rsid_map.txt.gz",
    known_hash="sha256:477423a19b1eb6269c7dfdf7926a10a2483333be3a895e6474025e9cac1b3a6c",
    load=_load_gsa_rsid_map,
)
GSA_CHRPOS_MAP = Resource(
    name="gsa_chrpos_map.txt.gz",
    url="https://sano-public.s3.eu-west-2.amazonaws.com/gsa_chrpos_map.txt.gz",
    known_hash="sha256:06b6351724a1f5beef6d18dcb1beb18c0d03f83b2a3257e9584cf0af40b276c6",
    load=_load_gsa_chrpos_map,
)

# Ensembl directory and filename release tag for each assembly.
_FASTA_RELEASES = {
    "NCBI36": ("release-54", "54."),
    # https://www.biostars.org/p/374149/#374219
    "GRCh37": ("grch37/release-96", ""),
    "GRCh38": ("release-96", ""),
}

# SHA-256 hash of each FASTA file, by assembly and chromosome
_FASTA_SHA256 = {
    "NCBI36": {
        "1": "sha256:084c52698742d787f109010a8ea85882b282d2a4b22bc147e1772c41681dfa7f",
        "2": "sha256:6c3e5fc759ab150ec29a0df29fd04802bd9290a6c1dea3b6e04642801925e103",
        "3": "sha256:0b6b77e108aa093ce8d4552863fafc80b54078fb7a8a1279d164ec49631d3780",
        "4": "sha256:4531b2f5b47121f3006f93a0e9669c1ddcd06d4b55c6fbba0f925b4d32f43d1d",
        "5": "sha256:45a50b3a72bbe04c46cdba90aa85b5fe51bea2c257395c33fe40d7698ec0d2d2",
        "6": "sha256:b7274103303db88b97a2e4bed9eec3f2777529f82d5bb41e90d978b6f27c8255",
        "7": "sha256:0dad7317ef41823380c6ee78f0157240d7f8cf477e793ef878fae57d3749062b",
        "8": "sha256:ba74ac27466627c20921a843d20235b5b9a91acbf370bdb98dccd6ce1cb9d8f8",
        "9": "sha256:6c7ad524f8b8e04000ff3c0cf3d0287143f47df8d3c212b5f613b3e66478a18f",
        "10": "sha256:3ba1c54e99169d6fcb88e1efb2bba43dba1271ef68538d9d51301008281ccace",
        "11": "sha256:7b8789494eeeb7bf003fe86e99d5c15a8e0acf17acce934033fcdc337a1a02a4",
        "12": "sha256:4153fd8f42f42339adb19945403d461351229c562183dbef6430bd820a63a6fd",
        "13": "sha256:8ae2aa6edec5a9e8fb381b0c2c8a0e4a23b73405589b248bd2165a015b095537",
        "14": "sha256:bafa340d81911fb0e5ea1ae348f288cb5ca6fb4ee93567c0514103bb9de66cb7",
        "15": "sha256:6da770fa221a76974f7cdec5b291c836a0e429aa78ae950373dd356c213f363e",
        "16": "sha256:f92343d6e3b0ea45323301c459fb71a10438b17681d1858833b2093b81224421",
        "17": "sha256:4c33a09796c2f75437d9a689adf2618233badb595d906e96585f93f7ccb40e9f",
        "18": "sha256:69592823d2a2cd4eb1fbdefbb63b3ec6dde7dc7638de0ae7e0e4e38eb99e3b6e",
        "19": "sha256:cc855b57634b8e5946da49bd3b4e8bb4db011398e54a877aaeb5228c8901db34",
        "20": "sha256:809f0a09978637dec8d6e349fbff0ebe799d558ccb7208954a56cf40e3bfe4ed",
        "21": "sha256:5cc29cf501dc6ad232c80ad03511df4d56205aaf1c4cc8f1016f28a2a533e77e",
        "22": "sha256:87b9b251051dbe17a36a5a7379924bfebbc77c3cf7721c6bd1cc96b97d47f8ef",
        "X": "sha256:542219a4dfb5b917a0865f0a44f50d925840d5dfb652197cfb23d5e4d5eeba89",
        "Y": "sha256:80d19880e75838fdfe72912fed71a2cb0689a1cf42339da4787363aadd6d5b3c",
        "MT": "sha256:89a3b8bf74b85b27be5055f46ff2c7de7fca966a0af816646e4cda2d37ed312d",
    },
    "GRCh37": {
        "1": "sha256:2f13339ef278b05fd7d80d60052ba12dbd661b6396024b2043a2c5ada07aab96",
        "2": "sha256:c4131d1f91d7180a01e54bad1fb0fdfe27729db02ccd7b14477ed6a7d569e44e",
        "3": "sha256:406a916cb2d6aee96ae930ec8fb8330229d58f8ea85a6e251990f21af4766ec2",
        "4": "sha256:644ced47c031ddd204fc280d423c1fb16604d8b1316988fbf976255b4814c530",
        "5": "sha256:11eb7716b6d992c8b60167afaca8930139189fab6d3f0e2f21a7e6175335e82d",
        "6": "sha256:a52f501ff4c8604e83aaefc7cf6d91747055eb928b4882090c82499daab3bafe",
        "7": "sha256:18c20b6a00b34466c417323c9a6adb361e0e12658f11bdd429d4e82356e6d2d5",
        "8": "sha256:f8cbde7f6933ddf4dad69a6d4ed33c8cadb2b8632f5f0214c581893fd6400fd0",
        "9": "sha256:5daf2e6b833f4d0ea182a905a8a2ea3619b61918ead1363dd43471ad2494f34c",
        "10": "sha256:18042d89d06631b8ca0f7e3cd5d34ce8f5a812cc16fce5ad5c7cf4aba5df4090",
        "11": "sha256:44affb43cbe2722bbdf631986d515cf3ddd4096f2177da14626612092c3d3e33",
        "12": "sha256:514e1550382b3bba6074712d8b80357f8ed5485211b677d6e246202f58e1d445",
        "13": "sha256:5b45240a317f204f6024eee59d79cbb979f93442fbaec6417d22269ed5f041f4",
        "14": "sha256:82848abc45f0e9a64b97f41f7294ea382eca47226f893c5a5a408f37d7ddd66d",
        "15": "sha256:8c76f26921c03fd0d20a0705612790c59aa397870f0f6e5c2f494512fe4671f6",
        "16": "sha256:15aef894a7ef7b2e9cfd5924a3a33fbd59f8d1b6e5190c928a85249cb4c7c4e2",
        "17": "sha256:ce461bcf639f0822207156b7a80a4997fa8f5d7b31a2d00e8c3e5298e40e5c6a",
        "18": "sha256:2d4481de3245d79de871299ed6c7f067dba7494b6950d2ac4949912fdb0d3a3a",
        "19": "sha256:6face4cdee067e30b0b80e1a2c862a6001a6c92a4afac22c2210dbc96fd8ddb0",
        "20": "sha256:67a8ad2e59bd707a05d5addc964acc6f6c3813a71a4dc71afaedc102a9e123c1",
        "21": "sha256:392e9acfdeb62a72a97fead0037362646958a78c59bdacf8448ee6481d8e479a",
        "22": "sha256:a2c4d852f3c03735936c1f3ddd84a8747a92b82f4cab17a9cdf69017bbe234f7",
        "X": "sha256:d98b7a967d6bae8eb92d56ed44d74d657236167b790945883302e2f0c423ef2a",
        "Y": "sha256:16659ca335349c5a0867a275b9266aa4d92fb071557c78663349db7ae30cee99",
        "MT": "sha256:ecd9227e48387e9173b72cb7862357d72377129d1453fad6e5f9639bb625eb8a",
    },
    "GRCh38": {
        "1": "sha256:05d4d42ed292962055afb9774a1a29a691d7b285fd85dbf9069c050a273e0d3c",
        "2": "sha256:c101aee8b217f7032d97b45b10c9a6472287375c629c0917f43d764166b774fa",
        "3": "sha256:c96a0107852535329c72460c568559f712768684f651f582ad0ef64535fa936e",
        "4": "sha256:8d824917fd1ec61d910a1c5ee00a441afd9b626c35ae502bb87d91183aff7ef3",
        "5": "sha256:edfc12333f6db48ef754315fb8e0e6729832ea6c852303e4fdd7a0f291a3838b",
        "6": "sha256:f686625e68fed0c94eb30cfdd55f12e21430116fe05e8b9705437715b90b12f7",
        "7": "sha256:d20985eabdf27638b81067c94189acc3e330730ba23f77c8ffa15576a590ad4a",
        "8": "sha256:f170dc70b367a16a8aab873adccb5e1594b264c2a746a6886cd6b87b0d0d5a25",
        "9": "sha256:e399412c9a905d6ac36e8547accdccbd7f25912bf52f56e90b97a6e543b37761",
        "10": "sha256:17a19a82c2777d41fba56fe0dfe3190995d0c8c24384d349ac44d9a21a70a510",
        "11": "sha256:9708e1fdb3dc9850a39b5ddb4ba762eeef9febb1e690ad251645e6fc6a76dc41",
        "12": "sha256:24fa780917bf4a14939c89e3e031a64dfca0b8e67bf19495c45e73570b17ff66",
        "13": "sha256:0985fa182ea9f1cd7da03e568423546b6babb29d9765fa081c36f69c818810f1",
        "14": "sha256:1a75fcedbfde2ea2d9d56cec8dc5ca35b36a8bcf85e37edc024a1fe4ef2d1a47",
        "15": "sha256:7f17face433949c4a0483a3a7780086c0b79809fa909a021c7f983209cfb9239",
        "16": "sha256:de40c8d4482fc843d35949adf40644f43feefef37769c9391507920c85613339",
        "17": "sha256:8ce6afd82a59f7621e1358ffc7bdb5aa0352f08eed9faa1c88110d9fafcc7994",
        "18": "sha256:e3b2bced25d99e29684f8d547d3877a3291e8bc5fcbbd93372e303acf87bc974",
        "19": "sha256:c6314bbffba1f32c35d8e7a4b4f1646cf1654982bec3f349db88d9e59c54933f",
        "20": "sha256:1b8cd336cc563d36595fc4148956fbafceb6441f6d8003ff2a78d7e31765d10c",
        "21": "sha256:550576cebf1e7b5c01b74e3b28469faa4f2b9067ff9fd07bed9df1c51abb51a6",
        "22": "sha256:974f97ac8ef7ffae971b63b47608feda327403be40c27e391ee4a1a78b800df5",
        "X": "sha256:9948f1c14ad63f3d874f2dbd352b4a096bddfe4bece30220bb80e5d7a0fc7f66",
        "Y": "sha256:9d85ec2fe5717e35632c7c9035b9393558119cc1430784bd429dad4a36b845e0",
        "MT": "sha256:f446a3d571e05d3ded44bf1d6c630fdced5e584c6651cf31f62fd4e13cbd1574",
    },
}


def _reference_sequence(assembly: str, chrom: str) -> Resource[ReferenceSequence]:
    """Describe the Ensembl FASTA file for one chromosome.

    References
    ----------
    1. Daniel R. Zerbino, Premanand Achuthan, Wasiu Akanni, M. Ridwan Amode,
       Daniel Barrell, Jyothish Bhai, Konstantinos Billis, Carla Cummins, Astrid Gall,
       Carlos García Girón, Laurent Gil, Leo Gordon, Leanne Haggerty, Erin Haskell,
       Thibaut Hourlier, Osagie G. Izuogu, Sophie H. Janacek, Thomas Juettemann,
       Jimmy Kiang To, Matthew R. Laird, Ilias Lavidas, Zhicheng Liu, Jane E. Loveland,
       Thomas Maurel, William McLaren, Benjamin Moore, Jonathan Mudge, Daniel N. Murphy,
       Victoria Newman, Michael Nuhn, Denye Ogeh, Chuang Kee Ong, Anne Parker,
       Mateus Patricio, Harpreet Singh Riat, Helen Schuilenburg, Dan Sheppard,
       Helen Sparrow, Kieron Taylor, Anja Thormann, Alessandro Vullo, Brandon Walts,
       Amonida Zadissa, Adam Frankish, Sarah E. Hunt, Myrto Kostadima, Nicholas Langridge,
       Fergal J. Martin, Matthieu Muffato, Emily Perry, Magali Ruffier, Dan M. Staines,
       Stephen J. Trevanion, Bronwen L. Aken, Fiona Cunningham, Andrew Yates, Paul Flicek
       Ensembl 2018.
       PubMed PMID: 29155950.
       doi:10.1093/nar/gkx1098
    2. NCBI 36, Ensembl release 54, Database version: 54.36p
    3. GRCh37.p13 (Genome Reference Consortium Human Reference 37),
       INSDC Assembly GCA_000001405.14, Ensembl GRCh37 release 96, Database
       version: 96.37
    4. GRCh38.p12 (Genome Reference Consortium Human Build 38),
       INSDC Assembly GCA_000001405.27, Ensembl release 96, Database
       version: 96.38
    """
    base, release = _FASTA_RELEASES[assembly]
    file = f"Homo_sapiens.{assembly}.{release}dna.chromosome.{chrom}.fa.gz"
    url = f"https://ftp.ensembl.org/pub/{base}/fasta/homo_sapiens/dna/{file}"

    def load(path: Path) -> ReferenceSequence:
        return ReferenceSequence(
            ID=chrom,
            url=url,
            path=os.fspath(path),
            assembly=assembly,
            species="Homo sapiens",
            taxonomy="x",
        )

    return Resource(
        name=f"fasta/{assembly}/{file}",
        url=url,
        known_hash=_FASTA_SHA256[assembly][chrom],
        load=load,
    )


REFERENCE_SEQUENCES = {
    assembly: {
        chrom: _reference_sequence(assembly, chrom)
        for chrom in REFERENCE_SEQUENCE_CHROMS
    }
    for assembly in _FASTA_RELEASES
}

FILES: tuple[Resource[object], ...] = (
    CHIP_CLUSTERS,
    LOW_QUALITY_SNPS,
    DBSNP_151_37_REVERSE,
    GSA_RSID_MAP,
    GSA_CHRPOS_MAP,
    *(
        resource
        for resources in REFERENCE_SEQUENCES.values()
        for resource in resources.values()
    ),
)
