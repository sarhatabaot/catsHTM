"""Cone search over tiny synthetic catsHTM fixtures — no network, always-on."""

from __future__ import annotations

import math

import numpy as np
import pytest
from synthcat import DEC_DEG, RA_DEG, write_catshtm

import catsHTM
from catsHTM import registry
from catsHTM.registry import Catalog


@pytest.mark.usefixtures("suppress_whitelist_warning")
def test_cone_search_returns_source_in_cone(tmp_path):
    write_catshtm(tmp_path, "SYNTH", {22: 0.075, 27: 350.9})

    cat, colcell, colunits = catsHTM.cone_search(
        "SYNTH",
        math.radians(RA_DEG),
        math.radians(DEC_DEG),
        10.0,
        catalogs_dir=str(tmp_path),
    )

    cat = np.atleast_2d(cat)
    assert cat.shape == (1, 35)
    assert math.degrees(cat[0, 0]) == pytest.approx(RA_DEG)
    assert math.degrees(cat[0, 1]) == pytest.approx(DEC_DEG)
    # arbitrary payload columns survive the round-trip
    assert cat[0, 22] == pytest.approx(0.075)
    assert cat[0, 27] == pytest.approx(350.9)
    # column names come from the .mat ColCell
    assert list(colcell[:2]) == ["RA", "Dec"]


@pytest.mark.usefixtures("suppress_whitelist_warning")
def test_cone_search_excludes_source_outside_radius(tmp_path):
    # Source sits at (RA, DEC); query a point ~72 arcsec away with a 10 arcsec cone.
    write_catshtm(tmp_path, "SYNTH", {})
    off_dec = DEC_DEG + 0.02  # 0.02 deg = 72 arcsec north

    cat, _, _ = catsHTM.cone_search(
        "SYNTH",
        math.radians(RA_DEG),
        math.radians(off_dec),
        10.0,
        catalogs_dir=str(tmp_path),
    )

    assert cat.size == 0


@pytest.mark.usefixtures("suppress_whitelist_warning")
def test_cone_search_wide_radius_keeps_offset_source(tmp_path):
    # Same offset source, but a cone wide enough (2 arcmin) to include it.
    write_catshtm(tmp_path, "SYNTH", {})
    off_dec = DEC_DEG + 0.02  # 72 arcsec

    cat, _, _ = catsHTM.cone_search(
        "SYNTH",
        math.radians(RA_DEG),
        math.radians(off_dec),
        120.0,
        catalogs_dir=str(tmp_path),
    )

    assert np.atleast_2d(cat).shape[0] == 1


def test_registered_catalog_needs_no_mat_and_names_columns(tmp_path):
    """The Phase 1 payoff: register a catalog with a column map, ship no .mat, and
    cone_search still works — MATLAB is no longer required — and returns the
    configured column names."""
    write_catshtm(tmp_path, "MYSURVEY", {5: 19.3}, write_mat=False)  # note: no .mat
    try:
        registry.register(Catalog(name="MYSURVEY", columns={"ra": 0, "dec": 1, "mag": 5}))
        cat, colcell, colunits = catsHTM.cone_search(
            "MYSURVEY",
            math.radians(RA_DEG),
            math.radians(DEC_DEG),
            10.0,
            catalogs_dir=str(tmp_path),
        )
        cat = np.atleast_2d(cat)
        assert cat.shape[0] == 1
        assert cat[0, 5] == pytest.approx(19.3)
        # names come from the descriptor; unmapped columns get generic names
        assert colcell[0] == "ra" and colcell[1] == "dec" and colcell[5] == "mag"
        assert colcell[2] == "col2"
    finally:
        registry._REGISTRY.pop("MYSURVEY", None)


def test_registered_ncat_in_file_is_honored(tmp_path):
    """A catalog with a non-default trixels-per-file grouping addresses the right
    file. With ncat_in_file=8, leaf id 0 -> ds 1 -> file floor(1/8)*8 = 0, matching
    the fixture's _000000 file."""
    write_catshtm(tmp_path, "GROUP8", {}, write_mat=False)
    try:
        registry.register(Catalog(name="GROUP8", ncat_in_file=8, columns={"ra": 0, "dec": 1}))
        cat, _, _ = catsHTM.cone_search(
            "GROUP8",
            math.radians(RA_DEG),
            math.radians(DEC_DEG),
            10.0,
            catalogs_dir=str(tmp_path),
        )
        assert np.atleast_2d(cat).shape[0] == 1
    finally:
        registry._REGISTRY.pop("GROUP8", None)


def test_repeated_cone_search_uses_index_cache(tmp_path):
    """Regression: the index cache is checked by key, not by scanning d.values()
    (which hold ndarrays). A second cone_search in one process must not raise, the
    cache-hit branch must be reachable, and only index arrays (no dead _name
    entries) are cached. Two+ searches, no cache clear in between."""
    write_catshtm(tmp_path, "CATA", {5: 1.0})
    write_catshtm(tmp_path, "CATB", {5: 2.0})
    for name in ("CATA", "CATB"):
        registry.register(Catalog(name=name))
    ra, dec = math.radians(RA_DEG), math.radians(DEC_DEG)
    try:
        a1 = catsHTM.cone_search("CATA", ra, dec, 10.0, catalogs_dir=str(tmp_path))  # caches CATA
        b = catsHTM.cone_search(
            "CATB", ra, dec, 10.0, catalogs_dir=str(tmp_path)
        )  # raised before fix
        a2 = catsHTM.cone_search("CATA", ra, dec, 10.0, catalogs_dir=str(tmp_path))  # cache hit
        assert np.atleast_2d(a1[0]).shape[0] == 1
        assert np.atleast_2d(b[0]).shape[0] == 1
        assert np.atleast_2d(a2[0]).shape[0] == 1
        # one index array per catalog; no "_name" entries
        assert sorted(name for _, name in catsHTM.reader.d) == ["CATA_HTM", "CATB_HTM"]
    finally:
        registry._REGISTRY.pop("CATA", None)
        registry._REGISTRY.pop("CATB", None)


@pytest.mark.usefixtures("suppress_whitelist_warning")
def test_missing_index_raises_and_is_not_cached(tmp_path):
    """Regression: a missing index was cached as an empty array, so searches kept
    failing after it appeared, e.g. when its drive was mounted."""
    write_catshtm(tmp_path / "unmounted", "SYNTH", {})
    mount = tmp_path / "mount"
    ra, dec = math.radians(RA_DEG), math.radians(DEC_DEG)

    def cone():
        return catsHTM.cone_search("SYNTH", ra, dec, 10.0, catalogs_dir=str(mount))[0]

    def match():
        return catsHTM.match_objects(
            [ra], [dec], "SYNTH", 10.0, coord_units="rad", catalogs_dir=str(mount)
        )

    for search in (cone, match):
        with pytest.raises(FileNotFoundError, match="SYNTH_htm.hdf5 does not exist"):
            search()
    assert not catsHTM.reader.d

    (tmp_path / "unmounted").rename(mount)
    assert np.atleast_2d(cone()).shape[0] == 1
    match()
