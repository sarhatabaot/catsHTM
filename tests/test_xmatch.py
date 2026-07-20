"""xmatch_2cats tests.

`test_match_cats` covers the core matcher directly (in-memory arrays, no HTM /
no files) — a real match assertion. The `xmatch_2cats` test below is a smoke
test: it drives the full pipeline over two tiny synthetic catalogs and asserts it
runs end-to-end without raising (catching import / wiring regressions). It does
not assert a match: xmatch derives trixel geometry from celestial.htm_build and
addresses trixel files by HTM ds_id, so producing an actual cross-match needs a
fixture that reproduces the real HTM tree/ds_id structure — beyond the minimal
single-level synthetic index. The overlap search does run (it finds the 8 base
trixels); the loads come back empty because the synthetic ds_id mapping doesn't
line up. Reproducing that structure is out of scope here.
"""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest
from synthcat import write_catshtm

import catsHTM
from catsHTM import registry
from catsHTM.registry import Catalog


def test_match_cats_finds_and_misses():
    """Unit-test the core matcher directly (no HTM / no files): given a
    declination-sorted catalog and a reference source, match_cats reports the
    nearest counterpart within the radius, and nothing when out of range."""
    # col 0 = RA, col 1 = Dec, radians; three sources ~206 arcsec apart in dec
    cat = np.array([[0.5, 0.000], [0.5, 0.001], [0.5, 0.002]])

    # a reference source coinciding with cat[1]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # PA is NaN at zero separation; unused here
        vec, res, ind_min = catsHTM.match_cats(
            cat, np.array([[0.5, 0.001]]), Radius=10, RadiusUnits="arcsec"
        )
    assert vec["Nfound"][0] == 1
    assert math.degrees(vec["MinDist"][0]) * 3600 == pytest.approx(0.0, abs=1e-6)
    assert ind_min[0] == 1  # points at cat[1]
    assert len(res) == 1 and res[0]["IndRef"] == 0 and int(res[0]["IndCat"][0]) == 1

    # a reference source far from every catalog source: no match
    vec2, res2, ind2 = catsHTM.match_cats(cat, np.array([[0.5, 0.5]]), Radius=10)
    assert vec2["Nfound"][0] == 0
    assert res2 == []
    assert np.isnan(ind2).all()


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
