"""Configure offline resources by default and run README examples with Sybil."""

import pytest
from sybil import Sybil
from sybil.parsers.markdown import PythonCodeBlockParser, SkipParser

from tests.support import FakeResources, default_provider_as


@pytest.fixture(autouse=True)
def _offline_resources():
    """Use fixture-backed resources as the default provider for each test."""
    with default_provider_as(FakeResources()):
        yield


pytest_collect_file = Sybil(
    parsers=[
        PythonCodeBlockParser(),
        SkipParser(),
    ],
    patterns=["README.md"],
    fixtures=["_offline_resources"],
).pytest()
