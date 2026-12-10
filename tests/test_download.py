"""download_catalog + _trixel_file_ids — driven by a localhost server over a tiny
synthetic catalog. Never a real (multi-TB) download."""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from synthcat import write_catshtm

import catsHTM
from catsHTM import registry
from catsHTM.download import _trixel_file_ids
from catsHTM.registry import Catalog


def test_trixel_file_ids():
    counts = np.zeros(400)
    counts[:8] = np.nan  # not a leaf of the tree
    counts[[99 - 1, 100 - 1, 250 - 1, 251 - 1]] = 1  # ids count from 1
    assert _trixel_file_ids(counts, 100) == [0, 100, 200]
    assert _trixel_file_ids(counts, 50) == [50, 100, 250]


@pytest.mark.usefixtures("suppress_whitelist_warning")
def test_download_catalog_fetches_index_mat_and_trixels(serve_dir, tmp_path):
    root, base = serve_dir
    write_catshtm(root, "MINI", {5: 9.0})  # 8-trixel synthetic catalog, with .mat
    registry.register(Catalog(name="MINI"))
    cache = tmp_path / "cache"
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            count = catsHTM.download_catalog(
                "MINI",
                catalogs_dir=str(cache),
                mirror_root=base,
                verify_tls=True,
                progress=False,
            )
        assert count == 3  # index + .mat + one trixel file
        got = sorted(p.name for p in (cache / "MINI").glob("MINI*"))
        assert got == ["MINI_htm.hdf5", "MINI_htmColCell.mat", "MINI_htm_000000.hdf5"]

        # resumable: a second run finds everything cached and downloads nothing new
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            again = catsHTM.download_catalog(
                "MINI",
                catalogs_dir=str(cache),
                mirror_root=base,
                verify_tls=True,
                progress=False,
            )
        assert again == 3
    finally:
        registry._REGISTRY.pop("MINI", None)
