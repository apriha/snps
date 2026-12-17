"""Fakes for the network: file downloads and the REST transport with its clock.

Each fake fails the test when asked for a response that was not queued.
"""

import io
import json
import urllib.error
from collections import deque
from email.message import Message
from pathlib import Path

import pytest

from snps.resources import _provider, _rest

WALL_TIME = 1_700_000_000


class FakeDownloader:
    """Stand-in for the file downloader that records each download.

    Each download gets the next response: bytes are written to the output file, an
    exception is raised.
    """

    def __init__(self, responses):
        self.pending = deque(responses)
        self.calls = []

    @property
    def urls(self):
        return [url for url, _ in self.calls]

    def __call__(self, url, output_file, pooch=None):
        self.calls.append((url, Path(output_file)))
        if not self.pending:
            pytest.fail(f"unexpected download of {url}")
        response = self.pending.popleft()
        if isinstance(response, BaseException):
            raise response
        Path(output_file).write_bytes(response)


def serve_downloads(monkeypatch, *responses):
    """Replace the file downloader with a ``FakeDownloader`` serving ``responses``."""
    downloader = FakeDownloader(responses)
    monkeypatch.setattr(_provider, "_download", downloader)
    return downloader


class FakeTransport:
    """Stand-in for ``urlopen`` and the ``time`` module used by the REST client.

    Requests get the queued responses in order. The monotonic clock starts at 0 and
    only advances when the client sleeps or a test moves ``now``, so rate limiting
    takes no real time; ``time()`` is ``wall_time`` plus ``now``.
    """

    def __init__(self):
        self.pending = deque()
        self.calls = []
        self.starts = []
        self.sleeps = []
        self.now = 0.0
        self.wall_time = WALL_TIME
        self.failed_bodies = []

    @property
    def urls(self):
        return [request.full_url for request, _ in self.calls]

    def install(self, monkeypatch):
        """Make the REST client use this transport and clock; return ``self``."""
        monkeypatch.setattr(_rest.urllib.request, "urlopen", self.urlopen)
        monkeypatch.setattr(_rest, "time", self)
        return self

    def urlopen(self, request, timeout):
        self.calls.append((request, timeout))
        self.starts.append(self.now)
        if not self.pending:
            pytest.fail(f"unexpected request to {request.full_url}")
        response = self.pending.popleft()
        if isinstance(response, urllib.error.HTTPError):
            self.failed_bodies.append(response.fp)
        if isinstance(response, Exception):
            raise response
        return response

    def monotonic(self):
        return self.now

    def time(self):
        return self.wall_time + self.now

    def sleep(self, seconds):
        assert all(body.closed for body in self.failed_bodies)
        self.sleeps.append(seconds)
        self.now += seconds

    def queue_bytes(self, data):
        body = io.BytesIO(data)
        self.pending.append(body)
        return body

    def queue_json(self, data):
        return self.queue_bytes(json.dumps(data, ensure_ascii=False).encode("utf-8"))

    def queue_error(self, error):
        self.pending.append(error)
        return error

    def queue_http_error(self, url, status, retry_after=None):
        headers = Message()
        if retry_after is not None:
            headers["Retry-After"] = retry_after
        error = urllib.error.HTTPError(
            url, status, "Synthetic HTTP error", headers, io.BytesIO(b"error")
        )
        return self.queue_error(error)
