"""TrixelStore + cone_search(fetch=True) — driven by a localhost HTTP server, no
real network (DESIGN.md: on-demand trixel store)."""

from __future__ import annotations

import inspect
import math
import ssl
import urllib.error
import warnings
from pathlib import Path

import numpy as np
import pytest
from synthcat import DEC_DEG, RA_DEG, write_catshtm

import catsHTM
from catsHTM import registry, store
from catsHTM.registry import Catalog


def _store(base, cache):
    return store.TrixelStore(base, cache)


def test_ensure_downloads_and_caches(serve_dir, tmp_path):
    root, base = serve_dir
    (root / "f.hdf5").write_bytes(b"payload")
    s = _store(base, tmp_path / "cache")
    p = s.ensure("f.hdf5")
    assert p == tmp_path / "cache" / "f.hdf5"
    assert p.read_bytes() == b"payload"


def test_ensure_uses_cache_without_redownload(serve_dir, tmp_path):
    root, base = serve_dir
    (root / "f.hdf5").write_bytes(b"payload")
    s = _store(base, tmp_path / "cache")
    s.ensure("f.hdf5")
    (root / "f.hdf5").unlink()  # gone from the server...
    assert s.ensure("f.hdf5").read_bytes() == b"payload"  # ...still served from cache


def test_ensure_optional_missing_returns_none(serve_dir, tmp_path):
    _, base = serve_dir
    assert _store(base, tmp_path / "cache").ensure("absent.mat", required=False) is None


def test_ensure_required_missing_raises(serve_dir, tmp_path):
    _, base = serve_dir
    with pytest.raises(FileNotFoundError):
        _store(base, tmp_path / "cache").ensure("absent.hdf5")


def test_ensure_retries_then_succeeds(monkeypatch, tmp_path):
    monkeypatch.setattr(store, "_sleep", lambda _s: None)  # no real backoff wait
    calls = {"n": 0}

    def flaky(self, url, tmp):
        calls["n"] += 1
        if calls["n"] < 3:
            raise ConnectionError("transient")
        Path(tmp).write_bytes(b"ok")

    monkeypatch.setattr(store.TrixelStore, "_download", flaky)
    s = store.TrixelStore("http://unused", tmp_path / "cache", attempts=5, verify_tls=True)
    assert s.ensure("f.hdf5").read_bytes() == b"ok"
    assert calls["n"] == 3


def test_from_catalog_builds_base_and_cache(tmp_path):
    cat = Catalog(name="GLADEplus", cat_dir="GLADEplus", base_url="GLADE/plus")
    s = store.TrixelStore.from_catalog(cat, tmp_path, "https://m.example/catsHTM", verify_tls=True)
    assert s.base_url == "https://m.example/catsHTM/GLADE/plus"
    assert s.cache_dir == tmp_path / "GLADEplus"


def test_from_catalog_looks_in_the_catalogs_directory(tmp_path):
    cat = Catalog(name="ALIAS", cat_dir="./SURVEY/DR2")
    s = store.TrixelStore.from_catalog(cat, tmp_path, "https://m.example/catsHTM")
    assert s.base_url == "https://m.example/catsHTM/SURVEY/DR2"
    assert s.cache_dir == tmp_path / "SURVEY/DR2"


@pytest.mark.parametrize(
    ("name", "tail"),
    [
        ("TMASS", "2MASS"),
        ("GAIADR2", "GAIA/DR2"),
        ("ztfDR1var", "ZTF/ztfDR1var"),
        ("PS1", "PS1/DR1"),
        ("GALEXAIS", "GALEX/DR6Plus7"),
        ("GLADEplus", "GLADE/plus"),
        ("FIRST", "FIRST"),
    ],
)
def test_builtin_catalogs_on_the_default_mirror(tmp_path, name, tail):
    s = store.TrixelStore.from_catalog(registry.get(name), tmp_path)
    assert s.base_url == f"{store.DEFAULT_MIRROR_ROOT}/{tail}"


def test_cone_search_fetches_a_catalog_whose_directory_is_not_its_name(serve_dir, tmp_path):
    root, base = serve_dir
    write_catshtm(root, "ALIAS", {5: 42.0}, write_mat=False)
    (root / "SURVEY").mkdir()
    (root / "ALIAS").rename(root / "SURVEY" / "DR2")
    registry.register(Catalog(name="ALIAS", cat_dir="SURVEY/DR2", columns={"val": 5}))
    try:
        cat, _, _ = catsHTM.cone_search(
            "ALIAS",
            math.radians(RA_DEG),
            math.radians(DEC_DEG),
            10.0,
            catalogs_dir=str(tmp_path / "cache"),
            fetch=True,
            mirror_root=base,
        )
        assert np.atleast_2d(cat)[0, 5] == pytest.approx(42.0)
    finally:
        registry._REGISTRY.pop("ALIAS", None)


def test_verify_tls_false_warns_once(tmp_path):
    with pytest.warns(UserWarning, match="TLS certificate verification is disabled"):
        store.TrixelStore("https://x", tmp_path / "a", verify_tls=False)
    with warnings.catch_warnings():  # already warned this test -> silent now
        warnings.simplefilter("error")
        store.TrixelStore("https://x", tmp_path / "b", verify_tls=False)


@pytest.mark.usefixtures("suppress_whitelist_warning")
def test_cone_search_fetch_downloads_only_what_is_needed(serve_dir, tmp_path):
    root, base = serve_dir
    write_catshtm(root, "REMOTE", {5: 42.0}, write_mat=False)  # served under <root>/REMOTE/
    registry.register(Catalog(name="REMOTE", columns={"ra": 0, "dec": 1, "val": 5}))
    cache = tmp_path / "cache"
    try:
        cat, colcell, _ = catsHTM.cone_search(
            "REMOTE",
            math.radians(RA_DEG),
            math.radians(DEC_DEG),
            10.0,
            catalogs_dir=str(cache),
            fetch=True,
            mirror_root=base,
            verify_tls=True,
        )
        cat = np.atleast_2d(cat)
        assert cat.shape[0] == 1
        assert cat[0, 5] == pytest.approx(42.0)
        assert colcell[5] == "val"
        # only the index + the single covering trixel were fetched
        got = sorted(p.name for p in (cache / "REMOTE").glob("REMOTE*"))
        assert got == ["REMOTE_htm.hdf5", "REMOTE_htm_000000.hdf5"]
    finally:
        registry._REGISTRY.pop("REMOTE", None)


@pytest.mark.usefixtures("suppress_whitelist_warning")
def test_load_trix_by_ind_fetches_trixel_via_store(serve_dir, tmp_path):
    root, base = serve_dir
    write_catshtm(root, "TRX", {5: 7.0}, write_mat=False)  # served under <root>/TRX/
    registry.register(Catalog(name="TRX"))
    cache = tmp_path / "cache"
    try:
        s = store.TrixelStore.from_catalog(registry.get("TRX"), cache, base, verify_tls=True)
        # trixel dataset id 1 -> file id 0 -> TRX_htm_000000.hdf5, fetched on demand
        trix = catsHTM.load_trix_by_ind("TRX", 1, catalogs_dir=str(cache), Verbose=False, store=s)[
            0
        ]
        assert (cache / "TRX" / "TRX_htm_000000.hdf5").exists()
        assert np.atleast_2d(trix)[0, 5] == pytest.approx(7.0)
    finally:
        registry._REGISTRY.pop("TRX", None)


@pytest.mark.parametrize(
    "function",
    [store.TrixelStore, catsHTM.cone_search, catsHTM.xmatch_2cats, catsHTM.download_catalog],
)
def test_tls_is_verified_by_default(function):
    assert inspect.signature(function).parameters["verify_tls"].default is True


@pytest.mark.parametrize("wrapped", [True, False])
def test_bad_certificate_fails_at_once(tmp_path, monkeypatch, wrapped):
    calls = []

    def refuse(self, url, tmp):
        calls.append(url)
        error = ssl.SSLCertVerificationError("bad")
        error.verify_message = "certificate has expired"
        raise urllib.error.URLError(error) if wrapped else error

    monkeypatch.setattr(store.TrixelStore, "_download", refuse)
    with pytest.raises(RuntimeError, match="certificate has expired.*verify_tls=False"):
        store.TrixelStore("https://x", tmp_path).ensure("f.hdf5", required=False)
    assert len(calls) == 1
