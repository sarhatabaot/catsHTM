"""HTM geometry used to build catalogs. Golden values come from MATLAB-built FIRST."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from catsHTM import htm

FIRST = Path(__file__).parent / "golden" / "first_trixels.csv"


def sky(n, seed=0):
    rng = np.random.default_rng(seed)
    return rng.uniform(0, 2 * np.pi, n), np.arcsin(rng.uniform(-1, 1, n))


def test_node_numbering():
    assert [htm.leaf_count(n) for n in (1, 2, 7)] == [8, 32, 32768]
    assert [htm.node_count(n) for n in (1, 2, 7)] == [8, 40, 43688]
    assert [htm.first_node(n) for n in (1, 2, 7)] == [1, 9, 10921]


def test_max_level_keeps_node_numbers_exact_in_float32():
    assert htm.node_count(htm.MAX_LEVEL) <= 2**24 < htm.node_count(htm.MAX_LEVEL + 1)


@pytest.mark.parametrize(
    ("n_sources", "level"),
    [(1, 4), (511_999, 4), (512_000, 5), (2_048_000, 6), (32_768_000, 8), (10**12, 10)],
)
def test_choose_level(n_sources, level):
    assert htm.choose_level(n_sources) == level


@pytest.mark.parametrize("level", range(1, 6))
def test_index_tree_links(level):
    table = htm.build_index(level, np.zeros(htm.leaf_count(level)))
    assert table.dtype == np.float32
    assert table.shape == (htm.node_count(level), 13)
    inner, leaves = table[: -htm.leaf_count(level)], table[-htm.leaf_count(level) :]
    assert np.isnan(table[:8, 1]).all() and not np.isnan(table[8:, 1]).any()
    assert np.isnan(leaves[:, 2:6]).all() and (leaves[:, 12] == 0).all()
    assert np.isnan(inner[:, 12]).all()
    # every node but the roots is the child of exactly one node, its father
    sons = inner[:, 2:6].astype(int)
    assert sorted(sons.ravel()) == list(range(9, htm.node_count(level) + 1))
    for father, four in enumerate(sons, start=1):
        assert (table[four - 1, 1] == father).all()
        assert (table[four - 1, 0] == table[father - 1, 0] + 1).all()


@pytest.mark.parametrize("level", [1, 4])
def test_poles_point_into_their_triangle(level):
    vertices = htm.root_vertices()
    for _ in range(level - 1):
        vertices = htm.subdivide(vertices)
    poles = htm.pole_vectors(vertices)
    centers = vertices.mean(axis=1)
    assert (np.einsum("npj,nj->np", poles, centers) > 0).all()
    # no corner lies outside its own triangle
    assert np.einsum("npj,ncj->npc", poles, vertices).min() > -1e-12


def test_index_holds_the_same_poles_used_to_assign():
    table = htm.build_index(3, np.zeros(htm.leaf_count(3))).astype(float)
    vertices = htm.subdivide(htm.subdivide(htm.root_vertices()))
    stored = htm.unit_vectors(table[-128:, 6:12:2], table[-128:, 7:12:2])
    np.testing.assert_allclose(stored, htm.pole_vectors(vertices), atol=1e-6)


def test_index_coordinate_ranges():
    poles = htm.build_index(3, np.zeros(htm.leaf_count(3)))[:, 6:12]
    assert poles[:, ::2].min() >= 0 and poles[:, ::2].max() <= np.float32(2 * np.pi)
    assert np.abs(poles[:, 1::2]).max() <= np.float32(np.pi / 2)


def test_assign_matches_matlab():
    golden = np.loadtxt(FIRST, delimiter=",")
    assert len(golden) > 50
    np.testing.assert_array_equal(htm.assign(golden[:, 0], golden[:, 1], 7), golden[:, 2])


def test_assign_agrees_with_testing_every_leaf():
    level = 4
    ra, dec = sky(2000)
    vertices = htm.root_vertices()
    for _ in range(level - 1):
        vertices = htm.subdivide(vertices)
    margin = np.einsum("kpj,nj->nkp", htm.pole_vectors(vertices), htm.unit_vectors(ra, dec)).min(
        axis=2
    )
    assert ((margin >= 0).sum(axis=1) == 1).all()
    expected = margin.argmax(axis=1) + htm.first_node(level)
    np.testing.assert_array_equal(htm.assign(ra, dec, level), expected)


def test_assign_edges_poles_and_corners():
    # Dec 0, RA multiples of 90 deg and the poles all lie on triangle edges
    ra, dec = (
        a.ravel()
        for a in np.meshgrid(np.radians(range(0, 361, 15)), np.radians(range(-90, 91, 15)))
    )
    for level in (1, 2, 5):
        nodes = htm.assign(ra, dec, level)
        offset = nodes - htm.first_node(level)
        assert ((offset >= 0) & (offset < htm.leaf_count(level))).all()
        # the chosen leaf really contains the point
        table = htm.build_index(level, np.zeros(htm.leaf_count(level))).astype(float)
        poles = htm.unit_vectors(table[nodes - 1, 6:12:2], table[nodes - 1, 7:12:2])
        assert np.einsum("npj,nj->np", poles, htm.unit_vectors(ra, dec)).min() > -1e-6


def test_assign_does_not_depend_on_batching(monkeypatch):
    ra, dec = sky(500)
    expected = htm.assign(ra, dec, 5)
    monkeypatch.setattr(htm, "_ASSIGN_BATCH", 7)
    np.testing.assert_array_equal(htm.assign(ra, dec, 5), expected)


def test_assign_rejects_bad_input():
    with pytest.raises(ValueError, match="finite"):
        htm.assign([np.nan], [0.0], 4)
    with pytest.raises(ValueError, match="equal length"):
        htm.assign([0.0, 1.0], [0.0], 4)
    for level in (0, 12):
        with pytest.raises(ValueError, match="between"):
            htm.assign([0.0], [0.0], level)
    with pytest.raises(TypeError):
        htm.assign([0.0], [0.0], 4.5)
