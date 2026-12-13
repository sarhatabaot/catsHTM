"""The HTM tree follows AstroPack's arithmetic bit for bit.

The ports below are line-by-line numpy translations of AstroPack's MATLAB functions
(celestial.coo.*, celestial.htm.*, catsHTM.computeHTMPolesVec), kept deliberately
literal: they are the reference, not an implementation to reuse.
"""

from __future__ import annotations

import numpy as np
import pytest

from catsHTM import celestial, htm


def ap_cosined2coo(c1, c2, c3):  # celestial.coo.cosined2coo
    lon = np.arctan2(c2, c1)
    sll = np.sqrt(c1**2 + c2**2)
    lat = np.zeros_like(lon)
    nz = sll != 0
    lat[nz] = np.arctan(c3[nz] / sll[nz])
    lat[~nz] = np.sign(c3[~nz]) * np.pi / 2
    lon[lon < 0] = 2 * np.pi + lon[lon < 0]
    return lon, lat


def ap_coo2cosined(lon, lat):  # celestial.coo.coo2cosined
    cos_lat = np.cos(lat)
    return np.cos(lon) * cos_lat, np.sin(lon) * cos_lat, np.sin(lat)


def ap_sphere_ang(ra1, de1, ra2, de2):  # celestial.coo.sphere_dist_fast, 2nd output
    dist = 2 * np.arcsin(
        np.sqrt(
            np.sin(0.5 * (de2 - de1)) ** 2
            + np.cos(de1) * np.cos(de2) * np.sin(0.5 * (ra2 - ra1)) ** 2
        )
    )
    dra = ra1 - ra2
    sin_pa = np.sin(dra) * np.cos(de2) / np.sin(dist)
    cos_pa = (np.sin(de2) * np.cos(de1) - np.cos(de2) * np.sin(de1) * np.cos(dra)) / np.sin(dist)
    ang = np.arctan2(sin_pa, cos_pa)
    ang[ang < 0] = 2 * np.pi + ang[ang < 0]
    return ang


def ap_cross(a, b):  # tools.math.geometry.cross_fast
    return np.stack(
        [
            a[:, 1] * b[:, 2] - a[:, 2] * b[:, 1],
            a[:, 2] * b[:, 0] - a[:, 0] * b[:, 2],
            a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0],
        ],
        axis=1,
    )


def ap_compute_htm_poles_vec(vertices):  # catsHTM computeHTMPolesVec; (n, corner, xyz)
    cv = [vertices[:, k] for k in range(3)]
    cen = [(cv[0][:, j] + cv[1][:, j] + cv[2][:, j]) / 3 for j in range(3)]
    cen_lon, cen_lat = ap_cosined2coo(*cen)
    pa = np.stack([ap_sphere_ang(cen_lon, cen_lat, *ap_cosined2coo(*cv[k].T)) for k in range(3)], 1)
    ordered = np.take_along_axis(vertices, np.argsort(pa, 1, kind="stable")[..., None], 1)
    out = []
    for a, b in ((0, 1), (1, 2), (2, 0)):
        out += ap_cosined2coo(*ap_cross(ordered[:, a], ordered[:, b]).T)
    return np.stack(out, 1)  # Poles1Lon, Poles1Lat, ..., Poles3Lat


def ap_polysphere_poles(lon, lat):  # celestial.htm.polysphere_poles, one polygon
    cd = np.stack(ap_coo2cosined(lon, lat), 1)
    cen_lon, cen_lat = ap_cosined2coo(*[np.array([np.mean(cd[:, j])]) for j in range(3)])
    corners = cd[np.argsort(ap_sphere_ang(cen_lon, cen_lat, lon, lat), kind="stable")]
    corners = np.vstack([corners, corners[:1]])
    return np.stack(ap_cosined2coo(*ap_cross(corners[:-1], corners[1:]).T), 1)


def tree(level):
    vertices = htm.root_vertices()
    for _ in range(level - 1):
        vertices = htm.subdivide(vertices)
    return vertices


def same_poles(ours, ref):
    """The same poles, bit for bit, starting from any side: (..., side, lon/lat).

    The sides are taken in order of position angle from the centroid, which is
    exactly 0 for a corner at the centroid's longitude (206 of 32,768 trixels at
    level 7). A 1-ULP difference between math libraries, here or in MATLAB, puts it
    just below 2pi instead, so the same poles start from another side. Searches test
    every side, so the order does not matter.
    """
    ours = np.asarray(ours).reshape(-1, 3, 2)
    ref = np.asarray(ref).reshape(-1, 3, 2)
    assert ours.shape == ref.shape
    match = np.zeros(len(ours), dtype=bool)
    for k in range(3):
        match |= np.all(ours == np.roll(ref, k, axis=1), axis=(1, 2))
    return bool(match.all())


def test_same_poles_allows_only_another_start():
    poles = np.arange(6.0).reshape(3, 2)
    assert same_poles(np.roll(poles, 1, axis=0), poles)
    assert not same_poles(poles[[0, 2, 1]], poles)  # another order, not a rotation
    nudged = poles.copy()
    nudged[1, 1] = np.nextafter(nudged[1, 1], 10)  # 1 ULP
    assert not same_poles(nudged, poles)


@pytest.fixture(autouse=True)
def _quiet():
    with np.errstate(divide="ignore", invalid="ignore"):
        yield


def test_angles_follow_cosined2coo():
    rng = np.random.default_rng(3)
    vec = np.vstack(
        [rng.normal(size=(10_000, 3)), [[0, 0, 1], [0, 0, -2], [1, 0, 0], [-1, -0.0, 0]]]
    )
    lon, lat = htm._lon_lat(vec)
    ref_lon, ref_lat = ap_cosined2coo(*vec.T)
    assert np.array_equal(lon, ref_lon) and np.array_equal(lat, ref_lat)


@pytest.mark.parametrize("level", range(1, 7))
def test_index_poles_follow_compute_htm_poles_vec(level):
    vertices = tree(level)
    ours = np.stack(htm._lon_lat(htm._poles(vertices)), -1)
    assert same_poles(ours, ap_compute_htm_poles_vec(vertices).reshape(-1, 3, 2))


@pytest.mark.parametrize("level", range(1, 6))
def test_leaf_corners_are_htm_build_corners(level):
    tri, levels = celestial.htm_build(level, Verbose=False)
    ptr = levels[level - 1]["ptr"]
    assert np.array_equal(ptr, htm.first_node(level) + np.arange(htm.leaf_count(level)))
    assert np.array_equal(np.array([tri[p - 1]["coo"] for p in ptr]), htm.leaf_corners(level))


@pytest.mark.parametrize("level", [1, 4])
def test_htm_build_poles_follow_polysphere_poles(level):
    tri, levels = celestial.htm_build(level, Verbose=False)
    for p in levels[level - 1]["ptr"]:
        coo = tri[p - 1]["coo"]
        assert same_poles(tri[p - 1]["PolesCoo"], ap_polysphere_poles(coo[:, 0], coo[:, 1]))


def test_htm_build_poles_bound_their_triangle():
    """Each trixel has three poles, and its centre is inside all three sides."""
    tri, levels = celestial.htm_build(3, Verbose=False)
    for p in levels[2]["ptr"]:
        poles = tri[p - 1]["PolesCoo"]
        assert poles.shape == (3, 2)
        coo = tri[p - 1]["coo"]
        centre = htm.unit_vectors(coo[:, 0], coo[:, 1]).mean(axis=0)
        assert np.all(htm.unit_vectors(poles[:, 0], poles[:, 1]) @ centre > 0)


def test_sphere_dist_ang():
    dist, ang = celestial.sphere_dist_ang(
        np.zeros(3), np.zeros(3), np.array([0, 0.1, 0]), np.array([0.1, 0, -0.1])
    )
    np.testing.assert_allclose(dist, 0.1)
    np.testing.assert_allclose(ang, [0, 3 * np.pi / 2, np.pi])  # from point 1 to point 2
    assert np.array_equal(
        ang,
        ap_sphere_ang(np.zeros(3), np.zeros(3), np.array([0, 0.1, 0]), np.array([0.1, 0, -0.1])),
    )
