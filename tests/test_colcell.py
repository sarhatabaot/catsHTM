"""Reading column names and units from ``<cat>_htmColCell.mat``, in each format wao-data uses."""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from scipy.io import savemat

from catsHTM import reader

NAMES = ["RA", "Dec", "z"]


def cells(values, shape):
    array = np.empty(shape, dtype=object)
    array.ravel()[:] = values
    return array


def write_v5(directory, name, mat):
    savemat(directory / f"{name}_htmColCell.mat", mat)


def write_v73(directory, name, mat):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        import hdf5storage

        hdf5storage.savemat(
            str(directory / f"{name}_htmColCell.mat"), mat, format="7.3", matlab_compatible=True
        )


@pytest.mark.parametrize("write", [write_v5, write_v73], ids=["v5", "v7.3"])
@pytest.mark.parametrize("shape", [(1, 3), (3, 1)], ids=["1xN", "Nx1"])
def test_names_and_units(tmp_path, write, shape):
    write(
        tmp_path,
        "X",
        {"ColCell": cells(NAMES, shape), "ColUnits": cells(["rad", "rad", ""], (1, 3))},
    )
    names, units = reader.load_colcell(str(tmp_path), "X")
    assert list(names) == NAMES
    assert list(units) == ["rad", "rad", " "]  # a missing unit is " "


def test_v73_reads_without_warnings(tmp_path):
    write_v73(
        tmp_path, "X", {"ColCell": cells(NAMES, (1, 3)), "ColUnits": cells(["rad"] * 3, (1, 3))}
    )
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        names, _ = reader.load_colcell(str(tmp_path), "X")
    assert list(names) == NAMES


def test_file_without_units(tmp_path):
    # As wao-data's WDEDR3maincat: names, and an empty array of units.
    write_v5(tmp_path, "X", {"ColCell": cells(NAMES, (1, 3)), "ColUnits": np.empty((0, 0))})
    names, units = reader.load_colcell(str(tmp_path), "X")
    assert list(names) == NAMES
    assert list(units) == [" "] * 3


def test_cone_search_names_from_v73(tmp_path):
    # cone_search builds its names from the same reader, so a v7.3 file gives plain names.
    write_v73(
        tmp_path, "X", {"ColCell": cells(NAMES, (1, 3)), "ColUnits": cells(["rad"] * 3, (1, 3))}
    )
    mat = reader._read_colcell(str(tmp_path / "X_htmColCell.mat"))
    names, units = reader._build_colcell(3, None, mat)
    assert list(names) == NAMES
    assert list(units) == ["rad"] * 3
