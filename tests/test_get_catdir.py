"""get_CatDir: the Phase-0 catalog-name unblock (DESIGN.md §5, Step 4)."""

from __future__ import annotations

import warnings

import pytest

from catsHTM.script import get_CatDir


def test_known_alias_is_mapped():
    # A whitelisted alias keeps its special on-disk directory.
    assert get_CatDir("TMASS") == "2MASS"
    assert get_CatDir("GAIAEDR3") == "GAIA/DRE3"


def test_whitelisted_passthrough_does_not_warn():
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # any warning becomes an error
        assert get_CatDir("FIRST") == "FIRST"


def test_unknown_name_passes_through_with_warning():
    # An unregistered name used to raise ValueError; now it resolves to its own
    # directory with a warning (Phase 1 registry replaces the Phase 0 pass-through).
    with pytest.warns(UserWarning, match="not registered"):
        assert get_CatDir("TOTALLYUNKNOWNCAT") == "TOTALLYUNKNOWNCAT"


def test_gladeplus_is_now_a_registered_builtin():
    # GLADEplus was the catalog that forced the marshal vendored reader; it is now
    # a built-in registry entry (with a column map), so it resolves without warning.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert get_CatDir("GLADEplus") == "GLADEplus"
