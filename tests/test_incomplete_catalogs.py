"""Catalogs with missing files: searches must fail rather than miss sources, and
downloads must not fill in one catalog with the files of another."""

from __future__ import annotations

import warnings

import h5py
import numpy as np
import pytest

import catsHTM
from catsHTM import files, registry, store
from catsHTM.registry import Catalog

ARCSEC = np.pi / 180 / 3600
LEVEL = 4  # its trixels are in files 0, 100, ..., 600


@pytest.fixture(autouse=True)
def _registered():
    names = ("INCA", "INCB")
    for name in names:
        registry.register(Catalog(name=name))
    yield
    for name in names:
        registry._REGISTRY.pop(name, None)


def _write(parent, name, *, n=1500, offset=0.0, value=1.0, half_sky=False):
    rng = np.random.default_rng(3)
    ra = rng.uniform(0, 2 * np.pi, n)
    dec = np.arcsin(rng.uniform(-1, 1, n))
    data = np.column_stack([ra, np.clip(dec + offset, -1.57, 1.57), np.full(n, value)])
    if half_sky:
        data = data[dec > 0]
    files.write_catalog(
        parent / name, name, data, ["RA", "Dec", "Value"], ["rad", "rad", ""], LEVEL
    )
    return data


def _xmatch(tmp_path, catalogs_dir, **kwargs):
    """The number of matches."""
    found = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        catsHTM.xmatch_2cats(
            "INCA",
            "INCB",
            catalogs_dir=str(catalogs_dir),
            Search_radius=2,
            QueryAllFun=lambda cat1, ind, *_args, **_kw: found.append(len(ind)),
            time_it=False,
            **kwargs,
        )
    return sum(found)


def _data_files(folder):
    return sorted(folder.glob("*_htm_*.hdf5"))


def _contents(folder):
    return {p.name: p.read_bytes() for p in folder.rglob("INC*") if p.is_file()}


# --- missing files -----------------------------------------------------------


@pytest.mark.parametrize("incomplete", ["INCA", "INCB"])
def test_xmatch_with_a_missing_file_fails(tmp_path, incomplete):
    _write(tmp_path, "INCA")
    _write(tmp_path, "INCB", offset=0.5 * ARCSEC)
    assert _xmatch(tmp_path, tmp_path) == 1500
    missing = _data_files(tmp_path / incomplete)[2]
    missing.unlink()
    with pytest.raises(FileNotFoundError, match=f"{missing.name}.*incomplete"):
        _xmatch(tmp_path, tmp_path)


def test_xmatch_with_a_missing_trixel_fails(tmp_path):
    _write(tmp_path, "INCA")
    _write(tmp_path, "INCB", offset=0.5 * ARCSEC)
    with h5py.File(_data_files(tmp_path / "INCB")[2], "a") as file:
        del file[next(key for key in file if not key.endswith("_Ind"))]
    with pytest.raises(FileNotFoundError, match="incomplete"):
        _xmatch(tmp_path, tmp_path)


def test_cone_search_with_a_missing_file_fails(tmp_path):
    data = _write(tmp_path, "INCA")
    for file in _data_files(tmp_path / "INCA"):
        file.unlink()
    with pytest.raises(FileNotFoundError, match="INCA_htm_.*incomplete"):
        catsHTM.cone_search("INCA", data[0, 0], data[0, 1], 5, catalogs_dir=str(tmp_path))


def test_load_trix_by_ind_still_returns_nothing_for_an_empty_trixel(tmp_path):
    _write(tmp_path, "INCA", half_sky=True)
    rows, _ = catsHTM.load_trix_by_ind("INCA", 1, catalogs_dir=str(tmp_path), Verbose=False)
    assert len(rows) == 0


@pytest.mark.parametrize("fetch", [False, True])
def test_xmatch_with_files_that_need_not_exist(serve_dir, tmp_path, fetch):
    """A survey of part of the sky has no files for the rest of it."""
    root, base = serve_dir
    _write(root, "INCA")
    expected = len(_write(root, "INCB", half_sky=True))
    assert len(_data_files(root / "INCB")) < len(_data_files(root / "INCA"))
    if fetch:
        matches = _xmatch(tmp_path, tmp_path / "cache", fetch=True, mirror_root=base)
    else:
        matches = _xmatch(tmp_path, root)
    assert matches == expected


# --- whole-catalog downloads -------------------------------------------------


def _download(base, cache):
    return catsHTM.download_catalog(
        "INCA", catalogs_dir=str(cache), mirror_root=base, progress=False, attempts=1
    )


def test_download_catalog_asks_only_for_files_that_exist(serve_dir, tmp_path, monkeypatch):
    root, base = serve_dir
    _write(root, "INCA", half_sky=True)
    asked = []
    download = store.TrixelStore._download
    monkeypatch.setattr(
        store.TrixelStore,
        "_download",
        lambda self, url, tmp: (asked.append(url), download(self, url, tmp))[1],
    )
    n_files = _download(base, tmp_path / "cache")
    assert n_files == len([url for url in asked if "checksum" not in url])
    assert _contents(tmp_path / "cache" / "INCA") == _contents(root / "INCA")


def test_incomplete_download_catalog_fails_after_trying_everything(serve_dir, tmp_path):
    root, base = serve_dir
    _write(root, "INCA")
    gap = _data_files(root / "INCA")[1]
    content = gap.read_bytes()
    gap.unlink()
    with pytest.raises(RuntimeError, match=f"1 of .* files.*{gap.name}"):
        _download(base, tmp_path / "cache")
    assert len(_data_files(tmp_path / "cache" / "INCA")) == len(_data_files(root / "INCA"))
    gap.write_bytes(content)  # and it can be resumed
    _download(base, tmp_path / "cache")
    assert _contents(tmp_path / "cache" / "INCA") == _contents(root / "INCA")


# --- downloading into another catalog ----------------------------------------


def _cone(row, base, folder):
    return catsHTM.cone_search(
        "INCA", row[0], row[1], 5, catalogs_dir=str(folder), fetch=True, mirror_root=base
    )[0]


def test_fetch_does_not_fill_in_a_different_catalog(serve_dir, tmp_path):
    root, base = serve_dir
    _write(root, "INCA", n=1400, value=2.0)
    data = _write(tmp_path, "INCA", value=1.0)
    for file in _data_files(tmp_path / "INCA"):
        file.unlink()
    before = _contents(tmp_path / "INCA")
    for attempt in (lambda: _cone(data[0], base, tmp_path), lambda: _download(base, tmp_path)):
        with pytest.raises(RuntimeError, match="not the same catalog"):
            attempt()
    assert _contents(tmp_path / "INCA") == before


def test_fetch_does_not_add_column_names_to_a_different_catalog(serve_dir, tmp_path):
    root, base = serve_dir
    _write(root, "INCA", n=1400)
    data = _write(tmp_path, "INCA")
    (tmp_path / "INCA" / "INCA_htmColCell.mat").unlink()
    with pytest.raises(RuntimeError, match="not the same catalog"):
        _cone(data[0], base, tmp_path)


def test_fetch_uses_a_complete_catalog_as_it_is(serve_dir, tmp_path):
    root, base = serve_dir
    _write(root, "INCA", n=1400, value=2.0)
    data = _write(tmp_path, "INCA", value=1.0)
    assert np.atleast_2d(_cone(data[0], base, tmp_path))[0, 2] == 1.0


def test_fetch_fills_in_a_copy_of_the_same_catalog(serve_dir, tmp_path, monkeypatch):
    """Such as one left by an earlier session. The index is compared once only."""
    root, base = serve_dir
    data = _write(root, "INCA")
    folder = tmp_path / "INCA"
    folder.mkdir()
    for name in ("INCA_htm.hdf5", "INCA_htmColCell.mat"):
        (folder / name).write_bytes((root / "INCA" / name).read_bytes())
    asked = []
    download = store.TrixelStore._download
    monkeypatch.setattr(
        store.TrixelStore,
        "_download",
        lambda self, url, tmp: (asked.append(url), download(self, url, tmp))[1],
    )
    for row in data[:200]:
        assert len(np.atleast_2d(_cone(row, base, tmp_path))) == 1
    assert sum(url.endswith("_htm.hdf5") for url in asked) == 1


def test_fetch_for_a_catalog_the_server_does_not_have(serve_dir, tmp_path):
    _, base = serve_dir
    data = _write(tmp_path, "INCA")
    for file in _data_files(tmp_path / "INCA"):
        file.unlink()
    with pytest.raises(FileNotFoundError, match="not found on the mirror"):
        _cone(data[0], base, tmp_path)
