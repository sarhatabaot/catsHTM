"""create_catalog: tables in, searchable catalogs out."""

from __future__ import annotations

import os
import stat
import warnings

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.table import MaskedColumn, QTable, Table
from astropy.utils.masked import Masked

import catsHTM
from catsHTM import builder, files, htm, reader, registry
from catsHTM.registry import Catalog

RA = np.array([10.0, 150.0, 359.9999])  # deg
DEC = np.array([-30.0, 22.0, 0.0])
MAG = np.array([15.5, 16.5, 17.5])


@pytest.fixture(autouse=True)
def _restore_registry():
    before = registry.all_catalogs()
    yield
    registry._REGISTRY.clear()
    registry._REGISTRY.update(before)


def frame(**extra):
    return pd.DataFrame({"ra": RA, "dec": DEC, "mag": MAG, **extra})


def create(tmp_path, data=None, name="TEST", **kwargs):
    kwargs.setdefault("coord_units", "deg")
    return catsHTM.create_catalog(frame() if data is None else data, name, tmp_path, **kwargs)


def search(tmp_path, i=0, name="TEST"):
    cat, names, units = catsHTM.cone_search(
        name, np.radians(RA[i]), np.radians(DEC[i]), 1, catalogs_dir=str(tmp_path)
    )
    return np.atleast_2d(cat), list(names), list(units)


def contents(directory):
    return {p.name: p.read_bytes() for p in directory.iterdir()}


# --- round trips ------------------------------------------------------------


def as_table():
    return Table({"ra": RA * u.deg, "dec": DEC * u.deg, "mag": MAG * u.mag})


def as_qtable():
    return QTable({"ra": RA * u.deg, "dec": DEC * u.deg, "mag": MAG * u.mag})


def as_radian_table():
    return Table({"ra": np.radians(RA) * u.rad, "dec": np.radians(DEC) * u.rad, "mag": MAG * u.mag})


@pytest.mark.parametrize("make", [as_table, as_qtable, as_radian_table])
def test_astropy_round_trip(tmp_path, make):
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # building and searching are both silent
        path = catsHTM.create_catalog(make(), "TEST", tmp_path)
        assert path == tmp_path / "TEST"
        for i in range(3):
            cat, names, units = search(tmp_path, i)
            np.testing.assert_allclose(cat, [[np.radians(RA[i]), np.radians(DEC[i]), MAG[i]]])
            assert names == ["ra", "dec", "mag"]
            assert units == ["rad", "rad", "mag"]


def test_dataframe_round_trip(tmp_path):
    create(tmp_path, column_units={"mag": "mag"})
    cat, names, units = search(tmp_path, 1)
    np.testing.assert_allclose(cat, [[np.radians(150), np.radians(22), 16.5]])
    assert names == ["ra", "dec", "mag"] and units == ["rad", "rad", "mag"]


def test_array_round_trip(tmp_path):
    data = np.column_stack([MAG, DEC, RA])
    create(
        tmp_path, data, ra=2, dec=1, column_names=["mag", "d", "r"], column_units=["mag", "", ""]
    )
    cat, names, units = search(tmp_path, 1)
    np.testing.assert_allclose(cat, [[np.radians(150), np.radians(22), 16.5]])
    assert names == ["r", "d", "mag"] and units == ["rad", "rad", "mag"]


def test_every_source_is_found(tmp_path):
    rng = np.random.default_rng(0)
    n = 300
    ra, dec = rng.uniform(0, 360, n), np.degrees(np.arcsin(rng.uniform(-1, 1, n)))
    create(tmp_path, pd.DataFrame({"ra": ra, "dec": dec, "id": np.arange(n)}))
    for i in range(n):
        cat, *_ = catsHTM.cone_search(
            "TEST", np.radians(ra[i]), np.radians(dec[i]), 1, catalogs_dir=str(tmp_path)
        )
        assert cat[:, 2].tolist() == [i]


def test_input_is_not_modified(tmp_path):
    data, array = frame(), np.column_stack([RA, DEC])
    before, array_before = data.copy(), array.copy()
    create(tmp_path, data)
    create(tmp_path, array, "ARR", column_names=["ra", "dec"])
    pd.testing.assert_frame_equal(data, before)
    np.testing.assert_array_equal(array, array_before)


# --- coordinates ------------------------------------------------------------


def test_units_are_required(tmp_path):
    with pytest.raises(ValueError, match="no unit"):
        create(tmp_path, coord_units=None)


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"coord_units": "rad"}, "but coord_units is 'rad'"),
        ({"coord_units": "arcmin"}, "must be 'deg' or 'rad'"),
        ({"column_units": {"ra": "hourangle"}}, "use degrees or radians"),
    ],
)
def test_bad_coordinate_units(tmp_path, kwargs, match):
    with pytest.raises(ValueError, match=match):
        create(tmp_path, as_table(), **kwargs)


def test_ra_is_wrapped(tmp_path):
    create(tmp_path, pd.DataFrame({"ra": [-1e-15, 360.0, 370.0, -10.0], "dec": [0.0, 1, 2, 3]}))
    found = [
        catsHTM.cone_search("TEST", np.radians(r), np.radians(d), 1, catalogs_dir=str(tmp_path))[0]
        for r, d in [(0, 0), (0, 1), (10, 2), (350, 3)]
    ]
    assert [len(f) for f in found] == [1, 1, 1, 1]
    ra = np.vstack(found)[:, 0]
    assert ((ra >= 0) & (ra < 2 * np.pi)).all()


@pytest.mark.parametrize(
    ("column", "value", "match"),
    [
        ("ra", np.nan, "missing RA or Dec"),
        ("dec", np.inf, "missing RA or Dec"),
        ("dec", 90.1, "beyond 90 degrees"),
        ("dec", -91, "beyond 90 degrees"),
    ],
)
def test_bad_coordinates(tmp_path, column, value, match):
    data = frame()
    data.loc[1, column] = value
    with pytest.raises(ValueError, match=rf"1 rows .*{match}.*row 1"):
        create(tmp_path, data)


def test_masked_coordinate_is_missing(tmp_path):
    table = as_table()
    table["ra"] = MaskedColumn(RA, mask=[False, True, False], unit="deg")
    with pytest.raises(ValueError, match="missing RA or Dec"):
        create(tmp_path, table)


def test_float32_coordinates_warn_and_poles_survive(tmp_path):
    dec = np.array([np.pi / 2, -np.pi / 2, 0], dtype=np.float32)  # rounds above pi/2
    data = pd.DataFrame({"ra": np.zeros(3), "dec": dec})
    with pytest.warns(UserWarning, match="lose precision: dec"):
        create(tmp_path, data, coord_units="rad")


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"ra": "lon"}, "ra='lon' is not a column"),
        ({"dec": 9}, "out of range"),
        ({"dec": "ra"}, "same column"),
    ],
)
def test_bad_coordinate_columns(tmp_path, kwargs, match):
    with pytest.raises(ValueError, match=match):
        create(tmp_path, **kwargs)


def test_column_names_ignore_case_unless_ambiguous(tmp_path):
    create(tmp_path, frame().rename(columns={"ra": "RA", "dec": "Dec"}))
    assert search(tmp_path)[1] == ["RA", "Dec", "mag"]
    both = frame(RA=RA, Ra=RA).drop(columns="ra")
    with pytest.raises(ValueError, match="several columns"):
        create(tmp_path, both, "TWO")


def test_text_coordinates(tmp_path):
    with pytest.raises(TypeError, match="'ra' is not numeric"):
        create(tmp_path, frame().assign(ra=["10:00:00"] * 3))


# --- other columns ----------------------------------------------------------


def test_columns_that_are_not_numbers_are_dropped(tmp_path):
    data = frame(
        label=["a", "b", "c"], when=pd.to_datetime(["2026-01-01"] * 3), flag=[True, False, True]
    )
    with pytest.warns(UserWarning, match="dropped .*: label, when$") as caught:
        create(tmp_path, data)
    assert caught[0].filename == __file__  # it points at the caller
    cat, names, _ = search(tmp_path)
    assert names == ["ra", "dec", "mag", "flag"]
    assert cat[0, 3] == 1.0


def test_multi_value_column_is_dropped(tmp_path):
    table = as_table()
    table["pair"] = np.zeros((3, 2))
    with pytest.warns(UserWarning, match="dropped .*: pair"):
        create(tmp_path, table)


@pytest.mark.parametrize("kind", ["astropy", "astropy quantity", "pandas", "pandas nullable"])
def test_missing_values_become_nan(tmp_path, kind):
    if kind == "astropy":
        data = as_table()
        data["n"] = MaskedColumn([1, 2, 3], mask=[True, False, False])
    elif kind == "astropy quantity":
        data = as_qtable()
        data["n"] = Masked([1.0, 2, 3], mask=[True, False, False]) * u.m
    elif kind == "pandas":
        data = frame(n=[np.nan, 2, 3])
    else:
        data = frame(n=pd.array([None, 2, 3], dtype="Int64"))
    create(tmp_path, data)
    assert np.isnan(search(tmp_path, 0)[0][0, 3])
    assert search(tmp_path, 1)[0][0, 3] == 2


@pytest.mark.parametrize("value", [2**53 + 1, -(2**53) - 1])
def test_large_integers_warn(tmp_path, value):
    with pytest.warns(UserWarning, match="not stored exactly.*: source_id"):
        create(tmp_path, frame(source_id=np.array([1, 2, value])))


def test_exact_integers_do_not_warn(tmp_path):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        create(tmp_path, frame(source_id=np.array([1, 2, 2**53])))


def test_big_endian_column(tmp_path):  # as read from FITS
    create(
        tmp_path,
        Table({"ra": RA.astype(">f8"), "dec": DEC.astype(">f8"), "n": np.arange(3, dtype=">i4")}),
    )
    assert search(tmp_path, 2)[0][0, 2] == 2


# --- the table as a whole ---------------------------------------------------


@pytest.mark.parametrize(
    ("data", "kwargs", "error", "match"),
    [
        (frame()[:0], {}, ValueError, "no rows"),
        (pd.DataFrame(), {}, ValueError, "no columns"),
        (frame().rename(columns={"mag": "ra"}), {}, ValueError, "duplicate column names: ra"),
        ([[1, 2]], {}, TypeError, "not list"),
        (np.zeros(3), {"column_names": ["ra"]}, TypeError, "two-dimensional"),
        (np.zeros((3, 2)), {}, ValueError, "column_names is required"),
        (np.zeros((3, 2)), {"column_names": ["ra"]}, ValueError, "must list 2 names"),
        (frame(), {"column_names": ["a", "b", "c"]}, ValueError, "only for arrays"),
        (frame(), {"column_units": ["deg"]}, ValueError, "must list 3 units"),
        (frame(), {"column_units": {"nope": "m"}}, ValueError, "unknown columns: nope"),
        (frame(), {"column_units": "deg"}, TypeError, "column_units must be"),
        (frame(), {"htm_level": 12}, ValueError, "between 1 and 11"),
        (frame(), {"htm_level": "high"}, TypeError, "must be an integer"),
    ],
)
def test_bad_input_leaves_nothing_behind(tmp_path, data, kwargs, error, match):
    with pytest.raises(error, match=match):
        create(tmp_path / "out", data, **kwargs)
    assert not (tmp_path / "out").exists()


def test_htm_level(tmp_path):
    def nodes(name):
        return reader.Number_of_trixels(name, str(tmp_path), name)

    create(tmp_path)
    create(tmp_path, name="TWO", htm_level=2)
    assert nodes("TEST") == htm.node_count(4)
    assert nodes("TWO") == htm.node_count(2)


@pytest.mark.parametrize("name", ["MY_CAT", "", "a/b", "..", "-x", "a b", 5])
def test_bad_name(tmp_path, name):
    with pytest.raises(ValueError, match="letters, digits and hyphens"):
        create(tmp_path, name=name)


@pytest.mark.parametrize("name", ["TMASS", "GLADEplus"])
def test_name_taken_by_a_built_in(tmp_path, name):
    with pytest.raises(ValueError, match="is taken"):
        create(tmp_path, name=name)


def test_registered(tmp_path):
    create(tmp_path, name="my-cat")
    assert registry.get("my-cat") == Catalog(name="my-cat")


# --- replacing a catalog ----------------------------------------------------


def test_refuses_to_replace_by_default(tmp_path):
    before = contents(create(tmp_path))
    with pytest.raises(FileExistsError, match="overwrite=True"):
        create(tmp_path, frame()[:1])
    assert contents(tmp_path / "TEST") == before


def test_replaced_catalog_is_read_in_the_same_session(tmp_path):
    create(tmp_path, htm_level=4)
    assert len(search(tmp_path, 1)[0]) == 1
    create(tmp_path, frame().assign(mag=99.0)[1:2], overwrite=True, htm_level=2)
    assert search(tmp_path, 1)[0][0, 2] == 99.0
    assert search(tmp_path, 0)[0].size == 0  # no longer there
    assert os.listdir(tmp_path) == ["TEST"]


def test_never_replaces_unrelated_files(tmp_path):
    (tmp_path / "TEST").mkdir()
    (tmp_path / "TEST" / "thesis.tex").write_text("precious")
    with pytest.raises(FileExistsError, match="thesis.tex"):
        create(tmp_path, overwrite=True)
    assert (tmp_path / "TEST" / "thesis.tex").read_text() == "precious"


@pytest.mark.parametrize("kind", ["file", "symlink"])
def test_never_replaces_what_is_not_a_directory(tmp_path, kind):
    target = tmp_path / "TEST"
    if kind == "file":
        target.write_text("precious")
    else:
        (tmp_path / "elsewhere").mkdir()
        target.symlink_to(tmp_path / "elsewhere")
    with pytest.raises(FileExistsError, match="not a plain directory"):
        create(tmp_path, overwrite=True)
    assert target.is_symlink() or target.read_text() == "precious"


@pytest.mark.parametrize("stage", ["write", "rename"])
def test_failure_leaves_the_old_catalog(tmp_path, monkeypatch, stage):
    before = contents(create(tmp_path))

    def boom(*args, **kwargs):
        raise OSError("disk full")

    if stage == "write":
        monkeypatch.setattr(files, "write_colcell", boom)  # the last file written
    else:
        rename = os.rename
        monkeypatch.setattr(
            builder.os, "rename", lambda a, b: boom() if a.name == "new" else rename(a, b)
        )
    with pytest.raises(OSError, match="disk full"):
        create(tmp_path, frame()[:1], overwrite=True)
    assert contents(tmp_path / "TEST") == before
    assert os.listdir(tmp_path) == ["TEST"]


def test_old_catalog_survives_even_if_it_cannot_be_put_back(tmp_path, monkeypatch):
    before = contents(create(tmp_path))
    rename = os.rename

    def broken(a, b):
        if a.name != "TEST":
            raise OSError("disk full")
        rename(a, b)

    monkeypatch.setattr(builder.os, "rename", broken)
    with pytest.raises(OSError, match="disk full"):
        create(tmp_path, overwrite=True)
    (work,) = tmp_path.iterdir()
    assert contents(work / "old") == before


def test_directory_has_ordinary_permissions(tmp_path):
    (tmp_path / "plain").mkdir()
    ordinary = stat.S_IMODE((tmp_path / "plain").stat().st_mode)
    assert stat.S_IMODE(create(tmp_path).stat().st_mode) == ordinary


# --- several copies of a catalog --------------------------------------------


@pytest.mark.parametrize("levels", [(7, 5), (4, 4)])
def test_two_copies_of_a_catalog(tmp_path, levels):
    """Regression: the second copy was searched with the index of the first."""
    for i, level in enumerate(levels):
        create(tmp_path / str(i), frame()[i : i + 1], htm_level=level)  # no source in common
    catsHTM.clear_index_cache()
    for _ in range(2):
        for i in (0, 1):
            assert search(tmp_path / str(i), i)[0][0, 2] == MAG[i]
            assert search(tmp_path / str(i), 1 - i)[0].size == 0


def test_relative_path_after_changing_directory(tmp_path, monkeypatch):
    for i in (0, 1):
        create(tmp_path / str(i), frame()[i : i + 1])
    for i in (0, 1):
        monkeypatch.chdir(tmp_path / str(i))
        assert search(".", i)[0][0, 2] == MAG[i]
