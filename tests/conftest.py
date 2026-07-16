"""Shared pytest fixtures for the catsHTM test suite."""

from __future__ import annotations

import warnings

import pytest

import catsHTM


@pytest.fixture(autouse=True)
def _clear_index_cache():
    """``script.py`` caches loaded index files in a module-level dict keyed by
    ``<cat>_HTM``. Clear it around every test so fixtures with reused catalog
    names never see a stale index."""
    catsHTM.script.d.clear()
    yield
    catsHTM.script.d.clear()


@pytest.fixture
def suppress_whitelist_warning():
    """Silence the Phase-0 'name not in whitelist' warning for tests that use
    synthetic catalog names on purpose."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*not in the built-in whitelist.*")
        yield
