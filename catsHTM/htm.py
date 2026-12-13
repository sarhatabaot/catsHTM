"""HTM geometry for building catalogs: the triangle tree and source assignment.

Ported from AstroPack (``catsHTM.saveHTMIndexFast`` / ``computeHTMPolesVec``), with
its arithmetic, so node numbers and poles match catalogs built in MATLAB. A level-L tree has L rounds of
triangles: the 8 roots are level 1, and the ``8 * 4**(L-1)`` triangles of the last
round are the leaves. Nodes are numbered from 1 across all rounds, roots first.

``celestial.htm_build`` builds the same tree, with a Python object per triangle:
``leaf_corners`` gives the same corners, without building it.
"""

from __future__ import annotations

import numpy as np

from . import celestial

# The index file stores node numbers as float32, exact only up to 2**24. A level-12
# tree has 44.7 million nodes.
MAX_LEVEL = 11

INDEX_COLUMNS = (
    "Level",
    "Father",
    "Son1",
    "Son2",
    "Son3",
    "Son4",
    "Poles1Lon",
    "Poles1Lat",
    "Poles2Lon",
    "Poles2Lat",
    "Poles3Lon",
    "Poles3Lat",
    "Nsrc",
)

MAX_AUTO_LEVEL = 10
_AUTO_LEVELS = range(4, MAX_AUTO_LEVEL + 1)
_AUTO_MAX_SOURCES = 1000
_BATCH = 100_000  # triangles per vectorized step; bounds the temporary arrays
_ASSIGN_BATCH = 20_000  # positions per step; small enough for the CPU cache


def check_level(level: int) -> None:
    if isinstance(level, bool) or not isinstance(level, (int, np.integer)):
        raise TypeError(f"HTM level must be an integer, got {level!r}")
    if not 1 <= level <= MAX_LEVEL:
        raise ValueError(f"HTM level must be between 1 and {MAX_LEVEL}, got {level}")


def leaf_count(level: int) -> int:
    """Number of leaves (trixels) in a tree of ``level`` levels."""
    return 8 * 4 ** (level - 1)


def node_count(level: int) -> int:
    """Number of nodes in a tree of ``level`` levels, all rounds included."""
    return 8 * (4**level - 1) // 3


def first_node(level: int) -> int:
    """Number (1-based) of the first triangle in round ``level``."""
    return node_count(level - 1) + 1


def choose_level(n_sources: int) -> int:
    """AstroPack's automatic level: the lowest of 4-10 that averages fewer than
    1000 sources per leaf over the whole sky."""
    for level in _AUTO_LEVELS:
        if n_sources / leaf_count(level) < _AUTO_MAX_SOURCES:
            break
    return level


def unit_vectors(ra, dec) -> np.ndarray:
    """Positions [rad] as points on the unit sphere, shape ``(..., 3)``."""
    cos_dec = np.cos(dec)
    return np.stack([np.cos(ra) * cos_dec, np.sin(ra) * cos_dec, np.sin(dec)], axis=-1)


def _lon_lat(vec):
    """Longitude in [0, 2pi) and latitude [rad] of vectors of any length, with the
    arithmetic of AstroPack's ``celestial.coo.cosined2coo``."""
    x, y, z = vec[..., 0], vec[..., 1], vec[..., 2]
    lon = np.arctan2(y, x)
    lon = np.where(lon < 0, 2 * np.pi + lon, lon)
    sll = np.sqrt(x**2 + y**2)
    with np.errstate(divide="ignore", invalid="ignore"):  # sll == 0 at the poles
        lat = np.where(sll != 0, np.arctan(z / sll), np.sign(z) * np.pi / 2)
    return lon, lat


def _normalize(vec):
    # As AstroPack's celestial.htm.gc_mid_section
    return vec / np.sqrt(np.sum(vec**2, axis=-1, keepdims=True))


def _root_lon_lat() -> np.ndarray:
    quarter = np.pi / 2
    north = [[(i, 0), (i + 1, 0), (i, 1)] for i in range(4)]
    south = [[(i, 0), (i, -1), (i + 1, 0)] for i in range(4)]
    return quarter * np.array(north + south, dtype=float)


def root_vertices() -> np.ndarray:
    """Corners of the 8 root triangles (4 northern, then 4 southern), ``(8, 3, 3)``:
    triangle, corner, xyz."""
    lon_lat = _root_lon_lat()
    return unit_vectors(lon_lat[..., 0], lon_lat[..., 1])


def leaf_corners(level: int) -> np.ndarray:
    """Longitude and latitude [rad] of the corners of the leaves, in node order,
    ``(n, 3, 2)``: leaf, corner, lon/lat. The same numbers as the ``coo`` of
    ``celestial.htm_build`` and AstroPack's ``celestial.htm.htm_build``."""
    check_level(level)
    if level == 1:
        return _root_lon_lat()  # htm_build keeps the roots' corners as given
    vertices = root_vertices()
    for _ in range(level - 1):
        vertices = subdivide(vertices)
    return np.stack(_lon_lat(vertices), axis=-1)


def subdivide(vertices: np.ndarray) -> np.ndarray:
    """Split each triangle into its 4 children. The child order is part of the
    format: it fixes the node numbers."""
    v1, v2, v3 = vertices[:, 0], vertices[:, 1], vertices[:, 2]
    m12, m23, m31 = _normalize(v1 + v2), _normalize(v2 + v3), _normalize(v3 + v1)
    children = np.empty((len(vertices), 4, 3, 3))
    children[:, 0] = np.stack([v1, m12, m31], axis=1)
    children[:, 1] = np.stack([v2, m23, m12], axis=1)
    children[:, 2] = np.stack([v3, m31, m23], axis=1)
    children[:, 3] = np.stack([m12, m23, m31], axis=1)
    return children.reshape(-1, 3, 3)


def pole_vectors(vertices: np.ndarray) -> np.ndarray:
    """Unit poles of each triangle's three sides, pointing into the triangle,
    ``(n, 3, 3)``: triangle, side, xyz."""
    return _normalize(_poles(vertices))


def _poles(vertices):
    """The poles as AstroPack's ``computeHTMPolesVec`` computes them: not of unit
    length, which leaves their longitude and latitude unchanged."""
    out = np.empty_like(vertices)
    for start in range(0, len(vertices), _BATCH):
        part = slice(start, start + _BATCH)
        out[part] = _side_poles(vertices[part])
    return out


def _side_poles(vertices):
    # Order the corners by position angle around the centroid, so that the cross
    # product of consecutive corners always points inward.
    lon, lat = _lon_lat(vertices)
    centroid = (vertices[:, 0] + vertices[:, 1] + vertices[:, 2]) / 3
    cen_lon, cen_lat = (c[:, None] for c in _lon_lat(centroid))
    angle = celestial.sphere_dist_ang(cen_lon, cen_lat, lon, lat)[1]
    order = np.argsort(angle, axis=1, kind="stable")  # MATLAB's sort is stable
    ordered = np.take_along_axis(vertices, order[..., None], axis=1)
    return np.cross(ordered, ordered[:, [1, 2, 0]])


def middle_sides(vertices: np.ndarray) -> np.ndarray:
    """Poles of the sides of each triangle's middle child, pointing into it,
    ``(n, 3, 3)``. Side ``k`` is the one shared with child ``k``, a corner."""
    middle = subdivide(vertices)[3::4]  # its corners: m12, m23, m31
    sides = _normalize(np.cross(middle[:, [2, 0, 1]], middle))
    inward = np.einsum("nkj,nj->nk", sides, middle.sum(axis=1)) > 0
    return np.where(inward[..., None], sides, -sides)


class Assigner:
    """Finds the leaf of each position, at one level. Keeps the triangles of every
    round (50 MB at level 10), so that assigning in pieces does not rebuild them.

    Descends the tree one round at a time. Only the middle one of a triangle's four
    children need be tested: a position is in it, or else beyond one of its sides and
    in the corner child there. Every position gets exactly one leaf, also one on an
    edge or, by a rounding error, just outside the triangle.
    """

    def __init__(self, level: int):
        check_level(level)
        self.level = level
        vertices = root_vertices()
        self._roots = pole_vectors(vertices)
        self._sides = []
        for _ in range(level - 1):
            if self._sides:
                vertices = subdivide(vertices)
            self._sides.append(middle_sides(vertices))

    def __call__(self, ra, dec) -> np.ndarray:
        """Leaf node number of each position [rad]. Every position gets exactly one."""
        ra, dec = np.asarray(ra, dtype=float), np.asarray(dec, dtype=float)
        if ra.ndim != 1 or ra.shape != dec.shape:
            raise ValueError("ra and dec must be one-dimensional and of equal length")
        if not (np.isfinite(ra).all() and np.isfinite(dec).all()):
            raise ValueError("ra and dec must be finite")

        result = np.empty(len(ra), dtype=np.int64)
        for start in range(0, len(ra), _ASSIGN_BATCH):
            part = slice(start, start + _ASSIGN_BATCH)
            points = unit_vectors(ra[part], dec[part])
            # 0-based position within the round: the root it is deepest inside, and down
            margin = np.einsum("kpj,nj->nkp", self._roots, points).min(axis=2)
            index = margin.argmax(axis=1)
            rows = np.arange(len(points))
            for sides in self._sides:
                margin = np.einsum("nkj,nj->nk", sides[index], points)
                side = margin.argmin(axis=1)
                index = 4 * index + np.where(margin[rows, side] <= 0, side, 3)
            result[part] = index
        return result + first_node(self.level)


def assign(ra, dec, level: int) -> np.ndarray:
    """Leaf node number of each position [rad]; see ``Assigner``."""
    return Assigner(level)(ra, dec)


def build_index(level: int, leaf_counts) -> np.ndarray:
    """The index table, one row per node and one column per ``INDEX_COLUMNS``.

    ``leaf_counts`` is the number of sources in each leaf, in node order. Absent
    values (a root's father, a leaf's sons, an inner node's count) are NaN.
    """
    check_level(level)
    leaf_counts = np.asarray(leaf_counts)
    if leaf_counts.shape != (leaf_count(level),):
        raise ValueError(f"expected {leaf_count(level)} leaf counts, got {leaf_counts.shape}")

    table = np.full((node_count(level), len(INDEX_COLUMNS)), np.nan, dtype=np.float32)
    vertices = root_vertices()
    for this in range(1, level + 1):
        if this > 1:
            vertices = subdivide(vertices)
        n = len(vertices)
        rows = table[first_node(this) - 1 : first_node(this) - 1 + n]  # a view
        rows[:, 0] = this - 1
        if this > 1:
            rows[:, 1] = first_node(this - 1) + np.arange(n) // 4
        if this < level:
            rows[:, 2:6] = first_node(this + 1) + 4 * np.arange(n)[:, None] + np.arange(4)
        rows[:, 6:12:2], rows[:, 7:12:2] = _lon_lat(_poles(vertices))
    rows[:, 12] = leaf_counts  # the last round is the leaves
    return table
