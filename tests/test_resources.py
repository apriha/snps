import inspect
import os
import re
import tempfile
import time
import unittest
from concurrent.futures import ThreadPoolExecutor

import pytest
import requests

from snps.resources import ResourceProvider, Resources
from snps.resources._table import FILES, REFERENCE_SEQUENCES
from tests import BaseSNPsTestCase
from tests.support import FakeResources
from tests.support.data import GRCH37_MT_URL

# Live integration tests contact the real resource servers and run only when downloads
# are explicitly enabled (the dedicated CI live-integration job).
DOWNLOADS_ENABLED = os.getenv("DOWNLOADS_ENABLED") == "true"


class TestResources(BaseSNPsTestCase):
    # --- offline behavior, served by the fixture-backed provider --------------

    def test_get_assembly_mapping_data(self):
        data = FakeResources().get_assembly_mapping_data("NCBI36", "GRCh37")
        self.assertEqual(sorted(data.keys()), ["1", "3"])

    def test_get_all_resources_gsa_resources(self):
        gsa_resources = FakeResources().get_all_resources()["gsa_resources"]
        self.assertEqual(len(gsa_resources["rsid_map"]), 8)
        self.assertEqual(len(gsa_resources["chrpos_map"]), 8)
        self.assertEqual(len(gsa_resources["dbsnp_151_37_reverse"]), 2)

    def test_get_chip_clusters(self):
        self.assertEqual(len(FakeResources().get_chip_clusters()), 8)

    def test_get_low_quality_snps(self):
        self.assertEqual(len(FakeResources().get_low_quality_snps()), 3)

    def test_get_reference_sequences(self):
        seqs = FakeResources().get_reference_sequences(chroms=["1"])
        self.assertEqual(len(seqs), 1)
        self.assertEqual(seqs["1"].ID, "1")
        self.assertEqual(seqs["1"].chrom, "1")
        self.assertEqual(seqs["1"].assembly, "GRCh37")
        self.assertEqual(seqs["1"].build, "B37")
        self.assertEqual(len(seqs["1"].sequence), 117)
        self.assertEqual(seqs["1"].md5, "6ac6176535ad0e38aba2d05d786c39b6")

    def test_get_par_lookup(self):
        fr = FakeResources()
        self.assertEqual(fr.get_par_lookup("rs758419898")["refsnp_id"], "758419898")
        # a merged RefSNP resolves to the snapshot it was merged into
        self.assertEqual(fr.get_par_lookup("rs113378274")["refsnp_id"], "72608386")

    def test_create_example_datasets(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            paths = Resources(cache_dir=tmpdir).create_example_datasets(tmpdir)

            self.assertEqual(len(paths), 2)
            self.assertTrue(paths[0].endswith("sample1.23andme.txt.gz"))
            self.assertTrue(paths[1].endswith("sample2.ftdna.csv.gz"))
            self.assertTrue(os.path.exists(paths[0]))
            self.assertTrue(os.path.exists(paths[1]))

    # --- live integration (real servers; gated to the live-integration job) ---

    @unittest.skipUnless(DOWNLOADS_ENABLED, "live downloads disabled")
    def test_get_assembly_mapping_data_live(self):
        data = Resources().get_assembly_mapping_data("NCBI36", "GRCh37")
        self.assertEqual(len(data), 25)

    @unittest.skipUnless(DOWNLOADS_ENABLED, "live downloads disabled")
    def test_get_gsa_rsid_chrpos_and_dbsnp_reverse_live(self):
        r = Resources()
        self.assertEqual(len(r.get_gsa_rsid()), 618540)
        self.assertEqual(len(r.get_gsa_chrpos()), 665608)
        self.assertEqual(len(r.get_dbsnp_151_37_reverse()), 2393418)

    @unittest.skipUnless(DOWNLOADS_ENABLED, "live downloads disabled")
    def test_get_chip_clusters_live(self):
        self.assertEqual(len(Resources().get_chip_clusters()), 2135214)

    @unittest.skipUnless(DOWNLOADS_ENABLED, "live downloads disabled")
    def test_get_low_quality_snps_live(self):
        self.assertEqual(len(Resources().get_low_quality_snps()), 56025)

    @unittest.skipUnless(DOWNLOADS_ENABLED, "live downloads disabled")
    def test_get_par_lookup_live(self):
        response = Resources().get_par_lookup("rs28736870")
        self.assertEqual(response["refsnp_id"], "28736870")
        self.assertIn("primary_snapshot_data", response)

    @unittest.skipUnless(DOWNLOADS_ENABLED, "live downloads disabled")
    def test_get_reference_sequences_live(self):
        # each assembly uses a distinct Ensembl FASTA base URL, so verify all three
        expected_urls = {
            "NCBI36": "https://ftp.ensembl.org/pub/release-54/fasta/homo_sapiens/dna/Homo_sapiens.NCBI36.54.dna.chromosome.MT.fa.gz",
            "GRCh37": GRCH37_MT_URL,
            "GRCh38": "https://ftp.ensembl.org/pub/release-96/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.MT.fa.gz",
        }
        r = Resources()
        for assembly, url in expected_urls.items():
            seqs = r.get_reference_sequences(assembly=assembly, chroms=["MT"])
            self.assertEqual(seqs["MT"].url, url)
            self.assertEqual(seqs["MT"].assembly, assembly)
            self.assertEqual(seqs["MT"].build, f"B{assembly[-2:]}")
            self.assertGreater(len(seqs["MT"].sequence), 0)

        # GRCh37 MT is the rCRS; pin its exact size and hash
        grch37 = r.get_reference_sequences(assembly="GRCh37", chroms=["MT"])
        self.assertEqual(len(grch37["MT"].sequence), 16569)
        self.assertEqual(grch37["MT"].md5, "c68f52674c9fb33aef52dcf399755519")

    @unittest.skipUnless(DOWNLOADS_ENABLED, "live downloads disabled")
    def test_upstream_files_unchanged(self):
        # Query Zenodo once per record and use parallel HEAD requests for the other files.
        records = {}
        live = {
            resource.name: zenodo_file(resource.url, records)
            for resource in FILES
            if "zenodo.org" in resource.url
        }
        others = [resource for resource in FILES if resource.name not in live]
        with ThreadPoolExecutor(max_workers=8) as executor:
            live.update(
                zip(
                    (resource.name for resource in others),
                    executor.map(head_metadata, others),
                )
            )
        changed = [
            f"{resource.name}: recorded {UPSTREAM[resource.name]}, "
            f"live {live[resource.name]}"
            for resource in FILES
            if live[resource.name] != UPSTREAM[resource.name]
        ]

        if changed:
            self.fail(
                "Upstream files changed; check each file, then update its hash in "
                "snps/resources/_table.py and its entry in UPSTREAM:\n"
                + "\n".join(changed)
            )


PROVIDER_METHODS = [
    name
    for name, member in vars(ResourceProvider).items()
    if callable(member) and not name.startswith("_")
]


@pytest.mark.parametrize("name", PROVIDER_METHODS)
def test_fake_resources_has_provider_method(name):
    def parameters(method):
        return [
            (parameter.name, parameter.kind, parameter.default)
            for parameter in inspect.signature(method).parameters.values()
        ]

    assert parameters(getattr(FakeResources, name)) == parameters(
        getattr(ResourceProvider, name)
    )


# Size in bytes and fingerprint of each upstream file when its hash was recorded: the
# Last-Modified header for Ensembl files, else the MD5 that the server reports.
UPSTREAM_TABLES = {
    "chip_clusters.tsv.gz": (14574686, "a3ef13221c2f633e12a548323ebc49ec"),
    "low_quality_snps.tsv.gz": (294493, "27dbd65ac81fcaba724a3a75adda7ebb"),
    "dbsnp_151_37_reverse.txt.gz": (16171887, "bf01c891e2ae25305a81912f4adfc229"),
    "gsa_rsid_map.txt.gz": (3209101, "a770e1194e55b52a22e72d6128df0fa5"),
    "gsa_chrpos_map.txt.gz": (8493697, "da5b7c1d72c57de1c91d041a1ef5d3ae"),
}
# Ensembl FASTA files, by assembly and chromosome
UPSTREAM_FASTA = {
    "NCBI36": {
        "1": (65485152, "Thu, 30 Apr 2009 14:51:18 GMT"),
        "2": (69481538, "Thu, 30 Apr 2009 14:51:14 GMT"),
        "3": (56900028, "Thu, 30 Apr 2009 14:51:07 GMT"),
        "4": (54749221, "Thu, 30 Apr 2009 14:50:54 GMT"),
        "5": (51886133, "Thu, 30 Apr 2009 14:51:08 GMT"),
        "6": (48873989, "Thu, 30 Apr 2009 14:51:12 GMT"),
        "7": (44928927, "Thu, 30 Apr 2009 14:51:15 GMT"),
        "8": (41621941, "Thu, 30 Apr 2009 14:50:58 GMT"),
        "9": (35091325, "Thu, 30 Apr 2009 14:51:09 GMT"),
        "10": (38378888, "Thu, 30 Apr 2009 14:51:19 GMT"),
        "11": (38195501, "Thu, 30 Apr 2009 14:51:16 GMT"),
        "12": (37824343, "Thu, 30 Apr 2009 14:51:16 GMT"),
        "13": (28031630, "Thu, 30 Apr 2009 14:50:54 GMT"),
        "14": (25746261, "Thu, 30 Apr 2009 14:50:59 GMT"),
        "15": (23771997, "Thu, 30 Apr 2009 14:50:34 GMT"),
        "16": (22787992, "Thu, 30 Apr 2009 14:50:53 GMT"),
        "17": (22331496, "Thu, 30 Apr 2009 14:51:13 GMT"),
        "18": (21858893, "Thu, 30 Apr 2009 14:50:57 GMT"),
        "19": (15582470, "Thu, 30 Apr 2009 14:51:08 GMT"),
        "20": (17329821, "Thu, 30 Apr 2009 14:51:19 GMT"),
        "21": (10004169, "Thu, 30 Apr 2009 14:51:17 GMT"),
        "22": (10051907, "Thu, 30 Apr 2009 14:51:16 GMT"),
        "X": (43860536, "Thu, 30 Apr 2009 14:51:17 GMT"),
        "Y": (6660876, "Thu, 30 Apr 2009 14:51:17 GMT"),
        "MT": (5461, "Thu, 30 Apr 2009 14:51:19 GMT"),
    },
    "GRCh37": {
        "1": (68379704, "Fri, 27 Nov 2015 17:11:04 GMT"),
        "2": (72516902, "Fri, 27 Nov 2015 17:20:27 GMT"),
        "3": (59313879, "Fri, 27 Nov 2015 17:29:05 GMT"),
        "4": (57147319, "Fri, 27 Nov 2015 17:36:22 GMT"),
        "5": (54083358, "Fri, 27 Nov 2015 17:43:34 GMT"),
        "6": (50974048, "Fri, 27 Nov 2015 17:50:07 GMT"),
        "7": (47001517, "Fri, 27 Nov 2015 17:56:28 GMT"),
        "8": (43448923, "Fri, 27 Nov 2015 18:08:03 GMT"),
        "9": (36572542, "Fri, 27 Nov 2015 18:13:15 GMT"),
        "10": (39900807, "Fri, 27 Nov 2015 18:19:05 GMT"),
        "11": (39829942, "Fri, 27 Nov 2015 18:24:24 GMT"),
        "12": (39532284, "Fri, 27 Nov 2015 18:29:44 GMT"),
        "13": (29198006, "Fri, 27 Nov 2015 18:34:04 GMT"),
        "14": (26867084, "Fri, 27 Nov 2015 18:37:49 GMT"),
        "15": (24884584, "Fri, 27 Nov 2015 18:41:14 GMT"),
        "16": (23814831, "Fri, 27 Nov 2015 18:44:41 GMT"),
        "17": (23386997, "Fri, 27 Nov 2015 18:47:57 GMT"),
        "18": (22766095, "Fri, 27 Nov 2015 18:50:53 GMT"),
        "19": (16422893, "Fri, 27 Nov 2015 18:56:12 GMT"),
        "20": (18066255, "Fri, 27 Nov 2015 18:53:37 GMT"),
        "21": (10716588, "Fri, 27 Nov 2015 19:00:19 GMT"),
        "22": (10529959, "Fri, 27 Nov 2015 18:58:54 GMT"),
        "X": (45816881, "Fri, 27 Nov 2015 18:02:18 GMT"),
        "Y": (6992083, "Fri, 27 Nov 2015 18:57:34 GMT"),
        "MT": (5526, "Fri, 27 Nov 2015 19:00:51 GMT"),
    },
    "GRCh38": {
        "1": (69273468, "Mon, 11 Mar 2019 18:20:14 GMT"),
        "2": (72794281, "Mon, 11 Mar 2019 18:21:23 GMT"),
        "3": (59761837, "Mon, 11 Mar 2019 18:20:24 GMT"),
        "4": (57378450, "Mon, 11 Mar 2019 18:20:25 GMT"),
        "5": (54485176, "Mon, 11 Mar 2019 18:20:25 GMT"),
        "6": (51500559, "Mon, 11 Mar 2019 18:20:25 GMT"),
        "7": (47416846, "Mon, 11 Mar 2019 18:20:26 GMT"),
        "8": (43616650, "Mon, 11 Mar 2019 18:20:26 GMT"),
        "9": (36536025, "Mon, 11 Mar 2019 18:20:27 GMT"),
        "10": (40015021, "Mon, 11 Mar 2019 18:20:21 GMT"),
        "11": (40108352, "Mon, 11 Mar 2019 18:20:21 GMT"),
        "12": (39795542, "Mon, 11 Mar 2019 18:20:21 GMT"),
        "13": (29525452, "Mon, 11 Mar 2019 18:20:21 GMT"),
        "14": (27164419, "Mon, 11 Mar 2019 18:20:22 GMT"),
        "15": (25214767, "Mon, 11 Mar 2019 18:20:22 GMT"),
        "16": (24238195, "Mon, 11 Mar 2019 18:20:22 GMT"),
        "17": (24104573, "Mon, 11 Mar 2019 18:21:21 GMT"),
        "18": (23296059, "Mon, 11 Mar 2019 18:20:22 GMT"),
        "19": (16689382, "Mon, 11 Mar 2019 18:20:23 GMT"),
        "20": (18833053, "Mon, 11 Mar 2019 18:20:23 GMT"),
        "21": (11787503, "Mon, 11 Mar 2019 18:20:23 GMT"),
        "22": (11389810, "Mon, 11 Mar 2019 18:20:24 GMT"),
        "X": (46167328, "Mon, 11 Mar 2019 18:20:27 GMT"),
        "Y": (7104682, "Mon, 11 Mar 2019 18:20:27 GMT"),
        "MT": (5400, "Mon, 11 Mar 2019 18:20:27 GMT"),
    },
}
UPSTREAM = {
    **UPSTREAM_TABLES,
    **{
        REFERENCE_SEQUENCES[assembly][chrom].name: metadata
        for assembly, chroms in UPSTREAM_FASTA.items()
        for chrom, metadata in chroms.items()
    },
}


def test_upstream_metadata_covers_every_file():
    assert set(UPSTREAM) == {resource.name for resource in FILES}


def is_transient(error):
    """Whether a failed request may succeed if repeated."""
    if isinstance(error, requests.HTTPError):
        return error.response.status_code in (429, 500, 502, 503, 504)
    return isinstance(
        error,
        (
            requests.ConnectionError,
            requests.Timeout,
            requests.exceptions.ChunkedEncodingError,
        ),
    )


def checked_response(method, url):
    """Return the response to a request, body included; raise for an error status."""
    response = requests.request(method, url, timeout=30, allow_redirects=True)
    response.raise_for_status()
    return response


def upstream_response(method, url):
    """Return ``checked_response(method, url)``, retrying transient failures.

    A connection failure, timeout, cut-off body or 429 or 5xx status is retried after
    1, 2 and 4 seconds; any other failure raises at once.
    """
    for delay in (1, 2, 4):
        try:
            return checked_response(method, url)
        except requests.RequestException as error:
            if not is_transient(error):
                raise
        time.sleep(delay)
    return checked_response(method, url)


def head_metadata(resource):
    """Return the size and fingerprint that a HEAD request reports for a resource."""
    response = upstream_response("HEAD", resource.url)
    if "ftp.ensembl.org" in resource.url:
        fingerprint = response.headers.get("Last-Modified")
    else:
        fingerprint = response.headers.get("ETag", "").strip('"')
    size = response.headers.get("Content-Length")
    return (None if size is None else int(size), fingerprint)


def zenodo_file(url, records):
    """Return the size and MD5 that the Zenodo API reports for a record file URL."""
    record, key = re.fullmatch(
        r"https://zenodo\.org/records/(\d+)/files/(.+)", url
    ).groups()
    if record not in records:
        response = upstream_response("GET", f"https://zenodo.org/api/records/{record}")
        records[record] = {
            file["key"]: (file["size"], file["checksum"].removeprefix("md5:"))
            for file in response.json()["files"]
        }
    return records[record].get(key)


def serve_upstream(monkeypatch, *outcomes):
    """Answer each request with the next outcome, a status code or an exception.

    Return the requested URLs and the delays slept between them.
    """
    remaining = list(outcomes)
    urls, delays = [], []

    def request(method, url, **kwargs):
        urls.append(url)
        outcome = remaining.pop(0)
        if isinstance(outcome, Exception):
            raise outcome
        response = requests.Response()
        response.status_code = outcome
        return response

    monkeypatch.setattr(requests, "request", request)
    monkeypatch.setattr(time, "sleep", delays.append)
    return urls, delays


UPSTREAM_URL = "https://zenodo.org/api/records/5047472"


def test_upstream_response_retries_three_transient_failures(monkeypatch):
    urls, delays = serve_upstream(
        monkeypatch,
        503,
        requests.ReadTimeout(),
        requests.exceptions.ChunkedEncodingError(),
        200,
    )

    assert upstream_response("GET", UPSTREAM_URL).status_code == 200
    assert urls == [UPSTREAM_URL] * 4
    assert delays == [1, 2, 4]


def test_upstream_response_raises_after_four_transient_failures(monkeypatch):
    error = requests.ConnectionError("connection reset while reading the body")
    urls, _ = serve_upstream(monkeypatch, 503, 503, 503, error)

    with pytest.raises(requests.ConnectionError) as excinfo:
        upstream_response("GET", UPSTREAM_URL)

    assert excinfo.value is error
    assert len(urls) == 4


def test_upstream_response_raises_a_client_error_at_once(monkeypatch):
    urls, delays = serve_upstream(monkeypatch, 404)

    with pytest.raises(requests.HTTPError):
        upstream_response("GET", UPSTREAM_URL)

    assert len(urls) == 1
    assert delays == []
