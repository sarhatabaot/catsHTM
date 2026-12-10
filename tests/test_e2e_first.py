"""Opt-in end-to-end: rebuild part of the MATLAB-built FIRST catalog and compare.

Gated like ``test_e2e.py``: needs ``CATSHTM_E2E=1`` and the network. Downloads the
FIRST index, column file and two data files (about 5 MB, cached), rebuilds them from
their own rows, and checks that nothing differs.
"""

from __future__ import annotations

import os
import tempfile
import warnings
from pathlib import Path

import h5py
import numpy as np
import pytest

from catsHTM import builder, htm, reader, registry
from catsHTM.store import TrixelStore

pytestmark = pytest.mark.e2e

if os.environ.get("CATSHTM_E2E") != "1":
    pytest.skip("set CATSHTM_E2E=1 to run the network e2e test", allow_module_level=True)

LEVEL = 7
DATA_FILES = ["FIRST_htm_010900.hdf5", "FIRST_htm_022300.hdf5"]


@pytest.fixture(scope="module")
def catalogs(tmp_path_factory):
    """Directories of the original files and of the rebuilt ones."""
    cache = Path(os.environ.get("CATSHTM_E2E_CACHE", Path(tempfile.gettempdir()) / "catshtm-e2e"))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # mirror's TLS-off warning
        store = TrixelStore.from_catalog(registry.get("FIRST"), cache)
        for filename in ["FIRST_htm.hdf5", "FIRST_htmColCell.mat", *DATA_FILES]:
            store.ensure(filename)
    original = store.cache_dir

    rows = []
    for filename in DATA_FILES:
        with h5py.File(original / filename) as f:
            rows += [f[key][()].T for key in f if not key.endswith("_Ind")]
    rows = np.vstack(rows)
    rows = rows[np.random.default_rng(0).permutation(len(rows))]
    names, units = reader.load_colcell(str(original), "FIRST")
    rebuilt = tmp_path_factory.mktemp("rebuilt")
    builder.write_catalog(rebuilt, "FIRST", rows, names, units, LEVEL)
    return original, rebuilt


@pytest.mark.parametrize("filename", DATA_FILES)
def test_data_files_match(catalogs, filename):
    original, rebuilt = (h5py.File(d / filename) for d in catalogs)
    with original, rebuilt:
        assert set(original) == set(rebuilt)
        for key in original:
            a, b = original[key], rebuilt[key]
            assert a.dtype == b.dtype and dict(a.attrs) == dict(b.attrs), key
            a, b = a[()], b[()]
            if not key.endswith("_Ind"):  # rows of equal Dec may come in any order
                a, b = (x[:, np.lexsort(x[::-1])] for x in (a, b))
            np.testing.assert_array_equal(a, b, err_msg=key)


def test_index_matches(catalogs):
    original, rebuilt = (h5py.File(d / "FIRST_htm.hdf5") for d in catalogs)
    with original, rebuilt:
        assert set(original) == set(rebuilt)
        assert dict(original["FIRST_HTM"].attrs) == dict(rebuilt["FIRST_HTM"].attrs)
        a, b = original["FIRST_HTM"][()].T, rebuilt["FIRST_HTM"][()].T
    assert a.dtype == b.dtype and a.shape == b.shape
    np.testing.assert_array_equal(a[:, :6], b[:, :6])  # depth, father, sons
    mine = b[:, 12] > 0
    np.testing.assert_array_equal(a[mine, 12], b[mine, 12])
    # A pole may be listed in another position, or with another RA at Dec +-90.
    p, q = (htm.unit_vectors(*(x[:, i:12:2].astype(float) for i in (6, 7))) for x in (a, b))
    distance = np.linalg.norm(p[:, :, None] - q[:, None], axis=-1)
    assert distance.min(axis=2).max() < 1e-6 and distance.min(axis=1).max() < 1e-6
