"""Cone search over tiny synthetic catsHTM fixtures — no network, always-on."""

from __future__ import annotations

import math

import numpy as np
import pytest
from synthcat import DEC_DEG, RA_DEG, write_catshtm

import catsHTM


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
