"""Smoke test for xmatch_2cats after the module split.

There was no runtime xmatch coverage before, so this guards the reader/xmatch
module boundary: it drives xmatch over two tiny synthetic catalogs and asserts it
runs end-to-end (setup + trixel iteration) without raising — catching import /
wiring regressions. It does not assert on match contents: the minimal fixture's
degenerate trixel poles don't produce a match, and building realistic multi-level
fixtures is out of scope here.
"""

from __future__ import annotations

import warnings

import pytest
from synthcat import write_catshtm

import catsHTM
from catsHTM import registry
from catsHTM.registry import Catalog


@pytest.mark.usefixtures("suppress_whitelist_warning")
def test_xmatch_2cats_runs_on_synthetic_catalogs(tmp_path):
    write_catshtm(tmp_path, "CATA", {5: 1.0})
    write_catshtm(tmp_path, "CATB", {5: 2.0})
    for name in ("CATA", "CATB"):
        registry.register(Catalog(name=name))
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result = catsHTM.xmatch_2cats(
                "CATA",
                "CATB",
                catalogs_dir=str(tmp_path),
                Search_radius=5,
                save_results=False,
                Verbose=False,
            )
        assert result is None  # the no-save path returns None; the point is it ran
    finally:
        registry._REGISTRY.pop("CATA", None)
        registry._REGISTRY.pop("CATB", None)


@pytest.mark.usefixtures("suppress_whitelist_warning")
def test_xmatch_2cats_fetches_both_catalogs(serve_dir, tmp_path):
    """xmatch_2cats(fetch=True) downloads each catalog's index, .mat and covering
    trixel(s) into an empty cache from the mirror."""
    root, base = serve_dir
    write_catshtm(root, "CATA", {5: 1.0})  # includes the .mat (xmatch needs it)
    write_catshtm(root, "CATB", {5: 2.0})
    for name in ("CATA", "CATB"):
        registry.register(Catalog(name=name))
    cache = tmp_path / "cache"
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            catsHTM.xmatch_2cats(
                "CATA",
                "CATB",
                catalogs_dir=str(cache),
                Search_radius=5,
                save_results=False,
                Verbose=False,
                time_it=False,
                fetch=True,
                mirror_root=base,
                verify_tls=True,
            )
        for name in ("CATA", "CATB"):
            got = sorted(p.name for p in (cache / name).iterdir())
            assert got == [f"{name}_htm.hdf5", f"{name}_htmColCell.mat", f"{name}_htm_000000.hdf5"]
    finally:
        registry._REGISTRY.pop("CATA", None)
        registry._REGISTRY.pop("CATB", None)
