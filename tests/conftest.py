"""Shared pytest fixtures for the catsHTM test suite."""

from __future__ import annotations

import warnings

import pytest

import catsHTM
from catsHTM import registry


@pytest.fixture(autouse=True)
def _clear_index_cache():
    """``script.py`` caches loaded index files in a module-level dict keyed by
    ``<cat>_HTM``; the registry warns once per unknown name. Clear both around
    every test so fixtures with reused catalog names stay isolated."""
    catsHTM.script.d.clear()
    registry._warned_unknown.clear()
    yield
    catsHTM.script.d.clear()
    registry._warned_unknown.clear()


@pytest.fixture
def suppress_whitelist_warning():
    """Silence the registry's 'catalog not registered' / 'no column map' warnings
    for tests that use unregistered synthetic catalog names on purpose."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*not registered.*")
        warnings.filterwarnings("ignore", message=".*no column map.*")
        yield
