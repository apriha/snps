import errno
import json
import pickle
import urllib.error
from copy import deepcopy
from email.utils import formatdate

import pytest

from snps.exceptions import ResourceError, SNPsError
from snps.resources import Resources, _rest
from tests.support.data import CHROMOSOMES
from tests.support.files import files_in
from tests.support.network import WALL_TIME, FakeTransport

ENSEMBL = "https://rest.ensembl.org"
NCBI = "https://api.ncbi.nlm.nih.gov/variation/v0/refsnp"
ENDPOINT = "/synthetic/rs990001"
URL = ENSEMBL + ENDPOINT


@pytest.fixture
def transport(monkeypatch):
    return FakeTransport().install(monkeypatch)


@pytest.fixture
def rest_client(transport):
    return _rest.RestClient(server=ENSEMBL, requests_per_second=15)


def test_resource_error_directly_subclasses_snps_error():
    assert ResourceError.__bases__ == (SNPsError,)


def test_get_sends_json_header_and_decodes_utf8_object(transport):
    server = "https://transport.invalid"
    endpoint = "/synthetic/a%2Fb/rs990001"
    result = {"id": "rs990001", "label": "café", "nested": {"count": 2}}
    body = transport.queue_json(result)

    client = _rest.RestClient(server=server, requests_per_second=15)
    assert client.get_json(endpoint) == result

    [(request, timeout)] = transport.calls
    assert request.get_method() == "GET"
    assert timeout == 30
    assert request.full_url == server + endpoint
    assert [
        value
        for name, value in request.header_items()
        if name.lower() == "content-type"
    ] == ["application/json"]
    assert body.closed


def test_http_429_recovers_after_fractional_delay_and_reuses_url(
    transport, rest_client
):
    error = transport.queue_http_error(URL, 429, "0.125")
    body = transport.queue_json({})

    assert rest_client.get_json(ENDPOINT) == {}

    assert transport.urls == [URL, URL]
    assert [timeout for _, timeout in transport.calls] == [30, 30]
    assert transport.sleeps == [0.125]
    assert error.fp.closed
    assert body.closed


def test_http_429_close_failure_aborts_retry(transport, rest_client, monkeypatch):
    error = transport.queue_http_error(URL, 429, "0.125")

    def fail_close():
        raise OSError("Synthetic close failure")

    with error.fp as body, monkeypatch.context() as patch:
        patch.setattr(body, "close", fail_close)
        with pytest.raises(ResourceError) as raised:
            rest_client.get_json(ENDPOINT)

    assert URL in str(raised.value)
    assert "429" in str(raised.value)
    assert raised.value.__cause__ is error
    assert transport.urls == [URL]
    assert transport.sleeps == []


@pytest.mark.parametrize(
    ("status", "sleeps", "starts"),
    [(429, [1, 1, 1], [0, 1, 2, 3]), (503, [1, 2, 4], [0, 1, 3, 7])],
)
def test_sleep_range_error_uses_retry_fallback(
    transport, rest_client, monkeypatch, status, sleeps, starts
):
    delay = 9223372036
    for _ in range(3):
        transport.queue_http_error(URL, status, str(delay))
    transport.queue_json({})
    sleep = transport.sleep
    rejected_delays = []

    def sleep_with_limit(seconds):
        if seconds == delay:
            rejected_delays.append(seconds)
            raise OSError(errno.EINVAL, "Synthetic unrepresentable timeout")
        sleep(seconds)

    monkeypatch.setattr(transport, "sleep", sleep_with_limit)

    assert rest_client.get_json(ENDPOINT) == {}

    assert rejected_delays == [delay] * 3
    assert transport.sleeps == sleeps
    assert transport.urls == [URL] * 4
    assert transport.starts == starts


@pytest.mark.parametrize(
    "retry_after",
    [
        None,
        "invalid",
        "-0.25",
        "NaN",
        "Infinity",
        "1_0",
        "１２",
        "+45",
        "1e2",
        formatdate(WALL_TIME + 3, usegmt=True) + ", junk",
    ],
)
def test_http_429_exhausts_three_retries_with_one_second_fallback(
    transport, rest_client, retry_after
):
    errors = [transport.queue_http_error(URL, 429, retry_after) for _ in range(4)]

    with pytest.raises(ResourceError) as raised:
        rest_client.get_json(ENDPOINT)

    assert URL in str(raised.value)
    assert "429" in str(raised.value)
    assert raised.value.__cause__ is errors[-1]
    assert transport.urls == [URL] * 4
    assert transport.sleeps == [1, 1, 1]
    assert all(error.fp.closed for error in errors)


@pytest.mark.parametrize(
    ("wall_time", "retry_after", "delay"),
    [
        (WALL_TIME, formatdate(WALL_TIME + 3, usegmt=True), 3),
        (WALL_TIME, formatdate(WALL_TIME - 3, usegmt=True), 0),
        # Each legacy date represents 1994-11-06 08:49:37 UTC, three seconds later.
        (784_111_774, "Sunday, 06-Nov-94 08:49:37 GMT", 3),
        (784_111_774, "Sun Nov  6 08:49:37 1994", 3),
        (784_111_774, "Sun Nov 06 08:49:37 1994", 3),
    ],
)
def test_http_429_retry_after_date_uses_wall_time(
    transport, rest_client, wall_time, retry_after, delay
):
    transport.wall_time = wall_time
    transport.queue_http_error(URL, 429, retry_after)
    transport.queue_json({"id": "rs990001"})

    assert rest_client.get_json(ENDPOINT) == {"id": "rs990001"}

    assert transport.starts == [0, delay]


def test_http_404_is_terminal_and_its_start_counts_toward_limit(transport, capsys):
    error = transport.queue_http_error(URL, 404)
    client = _rest.RestClient(server=ENSEMBL, requests_per_second=1)

    with pytest.raises(ResourceError) as raised:
        client.get_json(ENDPOINT)

    assert URL in str(raised.value)
    assert "404" in str(raised.value)
    assert raised.value.__cause__ is error
    assert transport.urls == [URL]
    assert transport.sleeps == []
    assert error.fp.closed
    assert capsys.readouterr().err == ""

    transport.queue_json({})
    assert client.get_json(ENDPOINT) == {}
    assert transport.starts == [0, 1]


@pytest.mark.parametrize(
    ("error_type", "delays", "message"),
    [
        (urllib.error.URLError, [], f"GET {URL} failed"),
        (TimeoutError, [1, 2, 4], f"GET {URL} failed: Synthetic transport failure"),
    ],
)
def test_transport_error_names_url_and_preserves_cause(
    transport, rest_client, error_type, delays, message
):
    errors = [
        transport.queue_error(error_type("Synthetic transport failure"))
        for _ in range(1 + len(delays))
    ]

    with pytest.raises(ResourceError) as raised:
        rest_client.get_json(ENDPOINT)

    assert str(raised.value) == message
    assert raised.value.__cause__ is errors[-1]
    assert transport.urls == [URL] * len(errors)
    assert transport.sleeps == delays


@pytest.mark.parametrize(
    ("data", "cause_type"),
    [
        (b"", None),
        (b"{", json.JSONDecodeError),
        (b"\xff", UnicodeDecodeError),
        (b"[]", None),
        (b"null", None),
    ],
)
def test_invalid_response_raises_resource_error(
    transport, rest_client, data, cause_type
):
    body = transport.queue_bytes(data)

    with pytest.raises(ResourceError) as raised:
        rest_client.get_json(ENDPOINT)

    assert URL in str(raised.value)
    if cause_type is not None:
        assert isinstance(raised.value.__cause__, cause_type)
    assert transport.urls == [URL]
    assert body.closed


def test_rolling_limit_counts_retries_and_is_per_client(transport):
    client = _rest.RestClient(server=ENSEMBL, requests_per_second=2)
    transport.queue_json({})
    transport.queue_http_error(URL, 429, "0.125")
    for _ in range(3):
        transport.queue_json({})

    assert client.get_json(ENDPOINT) == {}
    transport.now += 0.25
    transport.wall_time += 3600  # Wall time can jump without aging the rate window.
    assert client.get_json(ENDPOINT) == {}
    assert client.get_json(ENDPOINT) == {}
    other_client = _rest.RestClient(server=ENSEMBL, requests_per_second=2)
    assert other_client.get_json(ENDPOINT) == {}

    # Starts at 0 and 0.25 release capacity at 1 and 1.25 respectively.
    assert transport.starts == [0, 0.25, 1, 1.25, 1.25]


def test_pickled_rest_client_allows_request_after_monotonic_reset(transport):
    transport.now = 86_410
    client = _rest.RestClient(server=ENSEMBL, requests_per_second=1)
    transport.queue_json({"value": 1})
    transport.queue_json({"value": 2})

    assert client.get_json(ENDPOINT) == {"value": 1}
    state = pickle.dumps(client)
    transport.now = 10
    restored = pickle.loads(state)

    assert restored.get_json(ENDPOINT) == {"value": 2}
    assert transport.starts == [86_410, 10]
    assert transport.sleeps == []


def test_refsnp_follows_first_merge_id_and_paces_later_lookups(transport, tmp_path):
    transport.queue_json(
        {"merged_snapshot_data": {"merged_into": ["990003", "990002"]}}
    )
    transport.queue_json(
        {"merged_snapshot_data": {"merged_into": ["990004", "990005"]}}
    )
    primary = {
        "refsnp_id": "990004",
        "primary_snapshot_data": {"placements_with_allele": []},
        "opaque": {"example": ["preserved"]},
    }
    transport.queue_json(primary)
    subsequent = {**primary, "refsnp_id": "990007"}
    transport.queue_json({"nosnppos_snapshot_data": {"example": "unplaced"}})
    transport.queue_json(subsequent)
    resources = Resources(cache_dir=tmp_path)

    assert resources.get_par_lookup("rs990001") == primary
    assert resources.get_par_lookup("rs990006") is None
    assert resources.get_par_lookup("rs990007") == subsequent

    assert transport.urls == [
        f"{NCBI}/{rsid}" for rsid in ("990001", "990003", "990004", "990006", "990007")
    ]
    # All five starts share the NCBI limit of one request per second.
    assert transport.starts == [0, 1, 2, 3, 4]


def test_refsnp_reports_malformed_primary_at_merged_endpoint(transport, tmp_path):
    transport.queue_json({"merged_snapshot_data": {"merged_into": ["990003"]}})
    transport.queue_json({"primary_snapshot_data": {"placements_with_allele": {}}})
    resources = Resources(cache_dir=tmp_path)

    with pytest.raises(ResourceError, match=f"{NCBI}/990003"):
        resources.get_par_lookup("rs990001")


@pytest.mark.parametrize("after_merge", [False, True])
def test_refsnp_transport_failure_raises_resource_error(
    transport, tmp_path, after_merge
):
    failed_id = "990003" if after_merge else "990001"
    if after_merge:
        transport.queue_json({"merged_snapshot_data": {"merged_into": ["990003"]}})
    failed_url = f"{NCBI}/{failed_id}"
    error = transport.queue_http_error(failed_url, 404)
    resources = Resources(cache_dir=tmp_path)

    with pytest.raises(ResourceError) as raised:
        resources.get_par_lookup("rs990001")

    assert failed_url in str(raised.value)
    expected_urls = [f"{NCBI}/990001", failed_url] if after_merge else [failed_url]
    assert transport.urls == expected_urls
    assert error.fp.closed


@pytest.mark.parametrize(
    ("merged_into", "message"),
    [([], "Invalid RefSNP merge target"), (["990001"], "RefSNP merge cycle")],
)
def test_refsnp_invalid_merge_stops_after_one_lookup(
    transport, tmp_path, merged_into, message
):
    transport.queue_json({"merged_snapshot_data": {"merged_into": merged_into}})
    resources = Resources(cache_dir=tmp_path)

    with pytest.raises(ResourceError, match=message):
        resources.get_par_lookup("rs990001")

    assert transport.urls == [f"{NCBI}/990001"]


def test_resources_can_be_deepcopied_and_pickled_after_lookup(transport, tmp_path):
    resources = Resources(cache_dir=tmp_path)
    unplaced = {"nosnppos_snapshot_data": {"example": "unplaced"}}
    transport.queue_json(unplaced)
    assert resources.get_par_lookup("rs990001") is None

    copied = deepcopy(resources)
    restored = pickle.loads(pickle.dumps(resources))
    primary = {
        "refsnp_id": "990002",
        "primary_snapshot_data": {"placements_with_allele": []},
    }
    transport.queue_json(primary)
    transport.queue_json(unplaced)

    assert copied.get_par_lookup("rs990002") == primary
    assert restored.get_par_lookup("rs990003") is None
    assert transport.urls == [
        f"{NCBI}/{rsid}" for rsid in ("990001", "990002", "990003")
    ]


def test_assembly_mapping_rolls_back_then_caches_all_chromosomes(transport, tmp_path):
    urls = [
        f"{ENSEMBL}/map/human/NCBI36/{chromosome}/GRCh37" for chromosome in CHROMOSOMES
    ]
    payloads = [{"mappings": [], "opaque": chromosome} for chromosome in CHROMOSOMES]
    archive = tmp_path / "NCBI36_GRCh37.tar.gz"
    resources = Resources(cache_dir=tmp_path)
    initial_files = files_in(tmp_path)
    transport.queue_json(payloads[0])
    error = transport.queue_http_error(urls[1], 404)

    with pytest.raises(ResourceError) as raised:
        resources.get_assembly_mapping_data("NCBI36", "GRCh37")

    assert "404" in str(raised.value)
    assert urls[1] in str(raised.value)
    assert [url.removesuffix("?") for url in transport.urls] == urls[:2]
    assert error.fp.closed
    assert not archive.exists()
    assert files_in(tmp_path) == initial_files

    for payload in payloads:
        transport.queue_json(payload)
    result = resources.get_assembly_mapping_data("NCBI36", "GRCh37")

    assert [url.removesuffix("?") for url in transport.urls] == urls[:2] + urls
    assert result == dict(zip(CHROMOSOMES, payloads))
    assert list(result) == CHROMOSOMES
    assert archive.is_file()
    # Two starts from the failed run leave thirteen slots in the first second.
    assert transport.starts == [0] * 15 + [1] * 12

    cached_resources = Resources(cache_dir=tmp_path)
    assert cached_resources.get_assembly_mapping_data("NCBI36", "GRCh37") == result
    assert len(transport.calls) == 27


@pytest.mark.parametrize(
    ("status", "retry_after", "delay"),
    [(500, None, 1), (502, "later", 1), (503, "2.5", 2.5), (504, None, 1)],
)
def test_recovers_from_server_error(rest_client, transport, status, retry_after, delay):
    failure = transport.queue_http_error(URL, status, retry_after=retry_after)
    transport.queue_json({"id": "rs990001"})

    assert rest_client.get_json(ENDPOINT) == {"id": "rs990001"}
    assert transport.urls == [URL, URL]
    assert transport.sleeps == [delay]
    assert failure.fp.closed


def test_repeated_503_reports_last_failure(rest_client, transport):
    failures = [transport.queue_http_error(URL, 503) for _ in range(4)]

    with pytest.raises(ResourceError) as caught:
        rest_client.get_json(ENDPOINT)

    assert transport.urls == [URL] * 4
    assert transport.sleeps == [1, 2, 4]
    assert URL in str(caught.value)
    assert "503" in str(caught.value)
    assert caught.value.__cause__ is failures[-1]
    assert all(failure.fp.closed for failure in failures)


@pytest.mark.parametrize(
    "failure",
    [
        TimeoutError("request timed out"),
        ConnectionError("connection dropped"),
        urllib.error.URLError(TimeoutError("request timed out")),
        urllib.error.URLError(ConnectionError("connection dropped")),
    ],
    ids=["timeout", "connection", "wrapped-timeout", "wrapped-connection"],
)
def test_recovers_from_transport_error(rest_client, transport, failure):
    transport.queue_error(failure)
    transport.queue_json({})

    assert rest_client.get_json(ENDPOINT) == {}
    assert transport.urls == [URL, URL]
    assert transport.sleeps == [1]


def test_mixed_failures_share_one_retry_budget(rest_client, transport):
    server_error = transport.queue_http_error(URL, 500)
    rate_limit = transport.queue_http_error(URL, 429)
    transport.queue_error(ConnectionError("connection dropped"))
    last = transport.queue_error(urllib.error.URLError(TimeoutError("read timed out")))

    with pytest.raises(ResourceError) as caught:
        rest_client.get_json(ENDPOINT)

    assert transport.urls == [URL] * 4
    # The 429 uses its one-second fallback and consumes the second retry.
    assert transport.sleeps == [1, 1, 4]
    assert URL in str(caught.value)
    assert "read timed out" in str(caught.value)
    assert caught.value.__cause__ is last
    assert server_error.fp.closed
    assert rate_limit.fp.closed


def test_501_fails_immediately(rest_client, transport):
    failure = transport.queue_http_error(URL, 501)

    with pytest.raises(ResourceError) as caught:
        rest_client.get_json(ENDPOINT)

    assert transport.urls == [URL]
    assert transport.sleeps == []
    assert URL in str(caught.value)
    assert "501" in str(caught.value)
    assert caught.value.__cause__ is failure
    assert failure.fp.closed


def test_dns_failure_after_500_stops_retries(rest_client, transport):
    transport.queue_http_error(URL, 500)
    failure = transport.queue_error(urllib.error.URLError("name resolution failed"))

    with pytest.raises(ResourceError) as caught:
        rest_client.get_json(ENDPOINT)

    assert transport.urls == [URL, URL]
    assert transport.sleeps == [1]
    assert URL in str(caught.value)
    assert "name resolution failed" in str(caught.value)
    assert caught.value.__cause__ is failure
