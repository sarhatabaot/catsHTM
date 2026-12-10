"""Catalog writer: the files on disk, and reading them back through the package."""

from __future__ import annotations

import math

import h5py
import numpy as np
import pytest
from scipy.io import loadmat

import catsHTM
from catsHTM import builder, celestial, htm, reader

NAMES, UNITS = ["RA", "Dec", "Id"], ["rad", "rad", ""]


@pytest.fixture(autouse=True)
def _quiet(suppress_whitelist_warning):
    """These catalogs are deliberately unregistered."""


def make_data(n, seed=0):
    rng = np.random.default_rng(seed)
    ra, dec = rng.uniform(0, 2 * np.pi, n), np.arcsin(rng.uniform(-1, 1, n))
    return np.column_stack([ra, dec, np.arange(n, dtype=float)])


def write(root, data, level=4, name="TEST"):
    builder.write_catalog(root / name, name, data, NAMES, UNITS, level)
    return root / name


def test_files_written(tmp_path):
    data = make_data(1000)
    directory = write(tmp_path, data)
    nodes = htm.assign(data[:, 0], data[:, 1], 4)
    expected = {f"TEST_htm_{n:06d}.hdf5" for n in nodes // 100 * 100}
    assert {p.name for p in directory.iterdir()} == expected | {
        "TEST_htm.hdf5",
        "TEST_htmColCell.mat",
    }
    for n in set(nodes):
        with h5py.File(directory / f"TEST_htm_{n // 100 * 100:06d}.hdf5") as f:
            rows = f[f"htm_{n:06d}"][()].T
        mine = data[nodes == n]
        np.testing.assert_array_equal(rows, mine[np.argsort(mine[:, 1])])


@pytest.mark.parametrize(
    ("n", "sampled"),
    [(1, [1, 1]), (30, [1, 30]), (31, [1, 31, 31]), (65, [1, 31, 61, 65])],
)
def test_trixel_layout(tmp_path, n, sampled):
    # all in one trixel, given in descending Dec
    dec = np.linspace(0.6, 0.5, n)
    data = np.column_stack([np.full(n, 0.5), dec, np.arange(n)])
    directory = write(tmp_path, data, level=1)
    with h5py.File(directory / "TEST_htm_000000.hdf5") as f:
        assert set(f) == {"htm_000001", "htm_000001_Ind"}
        rows, index = f["htm_000001"], f["htm_000001_Ind"]
        assert rows.shape == (3, n) and rows.dtype == np.float64
        assert index.shape == (2, len(sampled)) and index.dtype == np.float64
        assert dict(rows.attrs) == {"NCOL": 3.0, "NROW": float(n)}
        assert (np.diff(rows[1]) >= 0).all()
        assert index[0].tolist() == sampled
        np.testing.assert_array_equal(index[1], rows[1][np.array(sampled) - 1])


def test_equal_dec_keeps_input_order(tmp_path):
    data = np.column_stack([np.linspace(0.5, 0.6, 50), np.full(50, 0.5), np.arange(50)])
    directory = write(tmp_path, data, level=1)
    with h5py.File(directory / "TEST_htm_000000.hdf5") as f:
        assert f["htm_000001"][2].tolist() == list(range(50))


def test_index_file(tmp_path):
    data = make_data(1000)
    directory = write(tmp_path, data, level=3)
    with h5py.File(directory / "TEST_htm.hdf5") as f:
        assert set(f) == {"TEST_HTM", "ColNames"}
        assert f["ColNames"].shape == (0, 0)
        index = f["TEST_HTM"]
        assert index.shape == (13, htm.node_count(3)) and index.dtype == np.float32
        assert index.attrs["Table.Col.1"] == b"Level"
        assert index.attrs["Table.Col.13"] == b"Nsrc"
        counts = index[12]
    assert np.nansum(counts) == 1000
    expected = np.bincount(htm.assign(data[:, 0], data[:, 1], 3) - 1, minlength=len(counts))
    np.testing.assert_array_equal(np.nan_to_num(counts), expected)


def test_colcell_file(tmp_path):
    directory = write(tmp_path, make_data(10))
    mat = loadmat(directory / "TEST_htmColCell.mat")
    assert mat["ColCell"].shape == mat["ColUnits"].shape == (1, 3)
    names, units = reader.load_colcell(str(directory), "TEST")
    assert list(names) == NAMES
    assert list(units) == ["rad", "rad", " "]  # the reader's spelling of "no unit"


def test_cone_search_finds_every_source(tmp_path):
    data = make_data(300)
    # on edges and corners of the mesh, across RA 0, and at both poles
    special = np.radians([[0, 0], [90, 0], [45, 0], [0, 45], [359.9999, 10], [0, 90], [0, -90]])
    data = np.vstack([data, np.column_stack([special, 1000 + np.arange(len(special))])])
    write(tmp_path, data)
    for row in data:
        found, names, _ = catsHTM.cone_search(
            "TEST", row[0], row[1], 1.0, catalogs_dir=str(tmp_path)
        )
        np.testing.assert_array_equal(found, [row])
        assert list(names) == NAMES


@pytest.mark.parametrize(("ra", "dec"), [(1.0, 0.3), (0.0, 0.0), (3.0, np.pi / 2), (6.28, -1.2)])
def test_cone_search_matches_brute_force(tmp_path, ra, dec):
    data = make_data(2000)
    write(tmp_path, data)
    radius = math.radians(20)  # spans many trixels
    found, _, _ = catsHTM.cone_search(
        "TEST", ra, dec, math.degrees(radius) * 3600, catalogs_dir=str(tmp_path)
    )
    distance = celestial.sphere_distance_fast(ra, dec, data[:, 0], data[:, 1])
    expected = data[distance < radius, 2]
    assert len(expected) > 20
    assert sorted(found[:, 2]) == sorted(expected)


def test_dec_range_load_used_by_xmatch(tmp_path):
    n = 100
    data = np.column_stack([np.full(n, 0.5), np.linspace(0.5, 0.6, n), np.arange(n)])
    write(tmp_path, data, level=1)
    rows, _ = reader.load_trix_by_ind(
        "TEST", 1, SearchParValue=[0.54, 0.55], catalogs_dir=str(tmp_path), Ncol=3, Verbose=False
    )
    wanted = data[(data[:, 1] >= 0.54) & (data[:, 1] <= 0.55), 2]
    assert set(wanted) <= set(rows[:, 2]) and len(rows) < n


def test_never_overwrites(tmp_path):
    directory = write(tmp_path, make_data(100))
    before = {p.name: p.read_bytes() for p in directory.iterdir()}
    with pytest.raises(FileExistsError):
        write(tmp_path, make_data(100, seed=1))
    assert {p.name: p.read_bytes() for p in directory.iterdir() if p.name in before} == before


@pytest.mark.parametrize("filename", ["TEST_htm.hdf5", "TEST_htmColCell.mat"])
def test_never_overwrites_index_or_colcell(tmp_path, filename):
    (tmp_path / "TEST").mkdir()
    existing = tmp_path / "TEST" / filename
    existing.write_bytes(b"precious")
    with pytest.raises(FileExistsError):
        write(tmp_path, make_data(10))
    assert existing.read_bytes() == b"precious"


@pytest.mark.parametrize(
    "data", [np.empty((0, 3)), np.zeros(3), np.full((1, 3), np.nan), np.zeros((2, 4))]
)
def test_bad_data_writes_nothing(tmp_path, data):
    with pytest.raises(ValueError):
        write(tmp_path, data)
    assert not (tmp_path / "TEST").exists()
