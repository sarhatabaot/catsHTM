"""Great-circle distance, and the cone cut that depends on it (issue #8)."""

from __future__ import annotations

import math

import numpy as np
import pytest
from synthcat import write_catshtm

import catsHTM
from catsHTM import celestial

ARCSEC = math.radians(1 / 3600)


def _sky(n=100_000):
    rng = np.random.default_rng(8)
    ra = rng.uniform(0, 2 * np.pi, n)
    dec = np.arcsin(rng.uniform(-1, 1, n))
    # The poles, and the whole-degree declinations (some of which gave NaN).
    edge = np.radians(np.arange(-90, 91))
    return np.r_[ra, np.zeros(edge.size)], np.r_[dec, edge]


def test_distance_to_itself_is_zero():
    ra, dec = _sky()
    # Exactly 0, never NaN: the arccos form rounded its argument past 1.
    assert np.all(celestial.sphere_distance_fast(ra, dec, ra, dec) == 0)


def test_distance_to_the_opposite_point_is_pi():
    ra, dec = _sky()
    dist = celestial.sphere_distance_fast(ra, dec, ra + np.pi, -dec)
    np.testing.assert_allclose(dist, np.pi, rtol=0, atol=1e-7)


def test_small_distance_is_accurate_across_ra_zero():
    ra, dec = math.radians(359.9999), 0.5
    dist = celestial.sphere_distance_fast(ra, dec, math.radians(0.0001), dec)
    assert dist == pytest.approx(math.radians(0.0002) * math.cos(dec), rel=1e-6)
    assert celestial.sphere_distance_fast(1.0, 0.5, 1.0, 0.5 + 1e-3 * ARCSEC) == pytest.approx(
        1e-3 * ARCSEC, rel=1e-6
    )


@pytest.mark.usefixtures("suppress_whitelist_warning")
@pytest.mark.parametrize("dec_deg", [-82, -12, -8, 8, 12, 82])
def test_cone_search_finds_a_source_at_the_search_position(tmp_path, dec_deg):
    write_catshtm(tmp_path, "SYNTH", ra_deg=0.0, dec_deg=dec_deg)
    cat, _, _ = catsHTM.cone_search(
        "SYNTH", 0.0, math.radians(dec_deg), 1.0, catalogs_dir=str(tmp_path)
    )
    assert np.atleast_2d(cat).shape == (1, 35)


@pytest.mark.usefixtures("suppress_whitelist_warning")
@pytest.mark.parametrize(("offset_arcsec", "found"), [(0.99, 1), (1.01, 0)])
def test_cone_search_radius_is_still_respected(tmp_path, offset_arcsec, found):
    write_catshtm(tmp_path, "SYNTH", ra_deg=0.0, dec_deg=12.0)
    dec = math.radians(12.0) + offset_arcsec * ARCSEC
    cat, _, _ = catsHTM.cone_search("SYNTH", 0.0, dec, 1.0, catalogs_dir=str(tmp_path))
    assert cat.shape[0] == found
