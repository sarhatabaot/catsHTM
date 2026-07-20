"""download_catalog + _trixel_file_ids — driven by a localhost server over a tiny
synthetic catalog. Never a real (multi-TB) download."""

from __future__ import annotations

import warnings

import pytest
from synthcat import write_catshtm

import catsHTM
from catsHTM import registry
from catsHTM.download import _trixel_file_ids
from catsHTM.registry import Catalog


@pytest.mark.parametrize(
    ("n_trixels", "ncat", "expected"),
    [
        (8, 100, [0]),
        (99, 100, [0]),
        (100, 100, [0, 100]),
        (250, 100, [0, 100, 200]),
        (5, 2, [0, 2, 4]),
    ],
)
def test_trixel_file_ids(n_trixels, ncat, expected):
    assert list(_trixel_file_ids(n_trixels, ncat)) == expected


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
        got = sorted(p.name for p in (cache / "MINI").iterdir())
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
