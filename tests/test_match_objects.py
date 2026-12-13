"""match_objects: for each object, exactly what cone_search returns, for all at once."""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest

import catsHTM
from catsHTM import files, match, registry
from catsHTM.registry import Catalog

ARCSEC = np.pi / 180 / 3600


def _arcsec(radians):
    return radians * (180.0 / math.pi) * 3600  # as match_objects converts it


@pytest.fixture(autouse=True)
def _registered():
    names = ("MATCHA", "MATCHB")
    for name in names:
        registry.register(Catalog(name=name))
    yield
    for name in names:
        registry._REGISTRY.pop(name, None)


def _write(parent, name, data, level=4, names=("RA", "Dec", "Value")):
    files.write_catalog(
        parent / name, name, data, list(names), ["rad", "rad", ""][: len(names)], level
    )


def _sky(n, seed=1, value=None):
    rng = np.random.default_rng(seed)
    ra = rng.uniform(0, 2 * np.pi, n)
    dec = np.arcsin(rng.uniform(-1, 1, n))
    return np.column_stack([ra, dec, np.arange(n, dtype=float) if value is None else value])


def _hard_positions(seed=2):
    """Random objects, plus the poles, RA 0/360, and the corners of the root trixels."""
    rng = np.random.default_rng(seed)
    ra = list(rng.uniform(0, 2 * np.pi, 300))
    dec = list(np.arcsin(rng.uniform(-1, 1, 300)))
    for r, d in [
        (0, 0),
        (2 * np.pi - 1e-9, 0.1),
        (1e-9, -0.1),
        (1.0, np.pi / 2),
        (4.0, -np.pi / 2),
    ]:
        ra.append(r)
        dec.append(d)
    for r in np.arange(4) * np.pi / 2:  # where the root trixels meet
        ra.append(r)
        dec.append(0.0)
    return np.array(ra), np.array(dec)


def _cone(name, ra, dec, radius, folder):
    cat, _, _ = catsHTM.cone_search(name, ra, dec, radius, catalogs_dir=str(folder))
    return cat if len(cat) else np.empty((0, 3))


def _rows(result, i):
    rows = result[result["object"] == i]
    return np.array([list(r) for r in rows[["RA", "Dec", "Value"]]]).reshape(len(rows), 3)


def _sorted(rows):
    return rows[np.lexsort((rows[:, 1], rows[:, 0]))]


@pytest.mark.parametrize(("level", "radius"), [(3, 3600), (5, 600), (5, 7200)])
def test_same_as_cone_search(tmp_path, level, radius):
    _write(tmp_path, "MATCHA", _sky(20000), level=level)
    ra, dec = _hard_positions()
    every = match.match_objects(
        ra, dec, "MATCHA", radius, coord_units="rad", nearest=False, catalogs_dir=str(tmp_path)
    )["MATCHA"]
    nearest = match.match_objects(
        ra, dec, "MATCHA", radius, coord_units="rad", catalogs_dir=str(tmp_path)
    )["MATCHA"]
    for i in range(len(ra)):
        expected = _cone("MATCHA", ra[i], dec[i], radius, tmp_path)
        assert np.array_equal(_sorted(_rows(every, i)), _sorted(expected))
        mine = nearest[nearest["object"] == i]
        if len(expected) == 0:
            assert len(mine) == 0
            continue
        dist = catsHTM.celestial.sphere_distance_fast(ra[i], dec[i], expected[:, 0], expected[:, 1])
        assert len(mine) == 1
        assert mine["dist"][0] == _arcsec(dist.min())
        assert mine["n_within"][0] == len(expected)
        assert (every["n_within"][every["object"] == i] == len(expected)).all()


def test_rows_are_sorted_by_object_then_distance(tmp_path):
    _write(tmp_path, "MATCHA", _sky(20000))
    ra, dec = _hard_positions()
    every = match.match_objects(
        ra, dec, "MATCHA", 7200, coord_units="rad", nearest=False, catalogs_dir=str(tmp_path)
    )["MATCHA"]
    keys = list(zip(every["object"], every["dist"], strict=True))
    assert keys == sorted(keys)


def test_two_sources_at_the_same_distance(tmp_path):
    step = 2 * ARCSEC
    data = np.array([[1.0 - step, 0.0, 1.0], [1.0 + step, 0.0, 2.0], [1.0, 0.5, 3.0]])
    _write(tmp_path, "MATCHA", data, level=2)
    nearest = match.match_objects(
        [1.0], [0.0], "MATCHA", 10, coord_units="rad", catalogs_dir=str(tmp_path)
    )["MATCHA"]
    assert len(nearest) == 1
    assert nearest["n_within"][0] == 2
    assert nearest["Value"][0] in (1.0, 2.0)
    again = match.match_objects(
        [1.0], [0.0], "MATCHA", 10, coord_units="rad", catalogs_dir=str(tmp_path)
    )["MATCHA"]
    assert again["Value"][0] == nearest["Value"][0]  # the same one every time


def test_a_source_at_the_radius(tmp_path):
    # A source at the radius, to the last bit, is left out, as cone_search leaves it out.
    data = np.array([[1.0, 0.0001, 1.0]])
    _write(tmp_path, "MATCHA", data, level=2)
    radius = _arcsec(catsHTM.celestial.sphere_distance_fast(1.0, 0.0, 1.0, 0.0001))
    for r in (radius, np.nextafter(radius, 0), np.nextafter(radius, np.inf)):
        expected = len(_cone("MATCHA", 1.0, 0.0, r, tmp_path))
        got = match.match_objects(
            [1.0], [0.0], "MATCHA", r, coord_units="rad", catalogs_dir=str(tmp_path)
        )
        assert len(got["MATCHA"]) == expected


def test_objects_without_a_match_and_twice(tmp_path):
    data = np.array([[1.0, 0.0, 7.0]])
    _write(tmp_path, "MATCHA", data, level=2)
    got = match.match_objects(
        [1.0, 3.0, 1.0], [0.0, 0.0, 0.0], "MATCHA", 5, coord_units="rad", catalogs_dir=str(tmp_path)
    )["MATCHA"]
    assert list(got["object"]) == [0, 2]
    assert list(got["Value"]) == [7.0, 7.0]


def test_no_objects(tmp_path):
    _write(tmp_path, "MATCHA", _sky(100))
    got = match.match_objects([], [], "MATCHA", 5, coord_units="deg", catalogs_dir=str(tmp_path))
    assert len(got["MATCHA"]) == 0
    assert got["MATCHA"].dtype.names == ("object", "dist", "n_within", "RA", "Dec", "Value")


def test_degrees_and_several_catalogs(tmp_path):
    _write(tmp_path, "MATCHA", _sky(5000, seed=1))
    _write(tmp_path, "MATCHB", _sky(5000, seed=2))
    ra, dec = _hard_positions()
    in_rad = match.match_objects(
        ra,
        dec,
        ["MATCHA", "MATCHB"],
        {"MATCHA": 3600, "MATCHB": 1800},
        coord_units="rad",
        catalogs_dir=str(tmp_path),
    )
    in_deg = match.match_objects(
        np.degrees(ra),
        np.degrees(dec),
        ["MATCHA", "MATCHB"],
        {"MATCHA": 3600, "MATCHB": 1800},
        coord_units="deg",
        catalogs_dir=str(tmp_path),
    )
    assert set(in_rad) == {"MATCHA", "MATCHB"}
    for name in in_rad:
        assert list(in_rad[name]["object"]) == list(in_deg[name]["object"])
        assert list(in_rad[name]["Value"]) == list(in_deg[name]["Value"])
    assert len(in_rad["MATCHB"]) < len(in_rad["MATCHA"])


def test_bigger_than_one_batch(tmp_path, monkeypatch):
    _write(tmp_path, "MATCHA", _sky(20000))
    ra, dec = _hard_positions()
    args = (ra, dec, "MATCHA", 3600)
    kwargs = {"coord_units": "rad", "nearest": False, "catalogs_dir": str(tmp_path)}
    whole = match.match_objects(*args, **kwargs)["MATCHA"]
    monkeypatch.setattr(match, "_BATCH_SOURCES", 50)
    in_pieces = match.match_objects(*args, **kwargs)["MATCHA"]
    assert np.array_equal(whole, in_pieces)


@pytest.mark.parametrize(
    ("kwargs", "error"),
    [
        ({"coord_units": None}, "coord_units"),
        ({"coord_units": "arcsec"}, "coord_units"),
        ({"ra": [1.0, 2.0]}, "as long"),
        ({"dec": [np.nan]}, "NaN"),
        ({"dec": [100.0], "coord_units": "deg"}, "90"),
        ({"radius": -1}, "positive"),
        ({"radius": {"MATCHB": 5}}, "no radius"),
    ],
)
def test_bad_input(tmp_path, kwargs, error):
    _write(tmp_path, "MATCHA", _sky(100))
    args = {"ra": [1.0], "dec": [0.5], "catalogs": "MATCHA", "radius": 5, "coord_units": "rad"}
    args.update(kwargs)
    with pytest.raises(ValueError, match=error):
        match.match_objects(**args, catalogs_dir=str(tmp_path))


def test_a_missing_file_fails(tmp_path):
    data = _sky(2000)
    _write(tmp_path, "MATCHA", data)
    for path in (tmp_path / "MATCHA").glob("MATCHA_htm_*.hdf5"):
        path.unlink()
    with pytest.raises(FileNotFoundError, match="MATCHA_htm_.*incomplete"):
        match.match_objects(
            data[:5, 0], data[:5, 1], "MATCHA", 5, coord_units="rad", catalogs_dir=str(tmp_path)
        )


def test_names_and_units(tmp_path):
    data = _sky(200)
    files.write_catalog(
        tmp_path / "MATCHA",
        "MATCHA",
        np.column_stack([data, data[:, 2]]),
        ["RA", "Dec", "dist", "dist"],
        ["rad", "rad", "arcsec", "deg"],
        3,
    )
    got = match.match_objects(
        data[:3, 0], data[:3, 1], "MATCHA", 1, coord_units="rad", catalogs_dir=str(tmp_path)
    )["MATCHA"]
    assert got.dtype.names == ("object", "dist", "n_within", "RA", "Dec", "dist_2", "dist_3")
    assert got.dtype.metadata["units"] == {
        "RA": "rad",
        "Dec": "rad",
        "dist_2": "arcsec",
        "dist_3": "deg",
    }


def test_downloads_only_what_the_objects_touch(serve_dir, tmp_path):
    root, base = serve_dir
    data = _sky(20000)
    _write(root, "MATCHA", data, level=5)
    cache = tmp_path / "cache"
    got = match.match_objects(
        data[:3, 0],
        data[:3, 1],
        "MATCHA",
        1,
        coord_units="rad",
        catalogs_dir=str(cache),
        fetch=True,
        mirror_root=base,
    )["MATCHA"]
    assert list(got["object"]) == [0, 1, 2]
    downloaded = sorted(p.name for p in (cache / "MATCHA").glob("MATCHA_htm_*.hdf5"))
    on_server = sorted(p.name for p in (root / "MATCHA").glob("MATCHA_htm_*.hdf5"))
    assert 0 < len(downloaded) <= 3 < len(on_server)


@pytest.mark.filterwarnings("ignore::RuntimeWarning")  # from sources_match's own code
def test_sources_match_is_deprecated(tmp_path):
    _write(tmp_path, "MATCHA", _sky(100))
    with pytest.warns(FutureWarning, match="match_objects"):
        catsHTM.sources_match("MATCHA", _sky(1)[:, :2], catalog_dir=str(tmp_path))


def test_exported():
    assert catsHTM.match_objects is match.match_objects
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert "match_objects" in catsHTM.script.__all__
