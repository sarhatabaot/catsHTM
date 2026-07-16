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
    # GLADEplus is absent from the legacy whitelist; it used to raise ValueError.
    with pytest.warns(UserWarning, match="not in the built-in whitelist"):
        assert get_CatDir("GLADEplus") == "GLADEplus"
