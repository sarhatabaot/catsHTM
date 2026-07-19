"""TrixelStore + cone_search(fetch=True) — driven by a localhost HTTP server, no
real network (DESIGN.md: on-demand trixel store)."""

from __future__ import annotations

import math
import warnings
from pathlib import Path

import numpy as np
import pytest
from synthcat import DEC_DEG, RA_DEG, write_catshtm

import catsHTM
from catsHTM import registry, store
from catsHTM.registry import Catalog


def _store(base, cache):
    # verify_tls=True avoids the TLS-off warning; http servers ignore it anyway.
    return store.TrixelStore(base, cache, verify_tls=True)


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


def test_verify_tls_false_warns_once(tmp_path):
    with pytest.warns(UserWarning, match="TLS certificate verification is disabled"):
        store.TrixelStore("https://x", tmp_path / "a")
    with warnings.catch_warnings():  # already warned this test -> silent now
        warnings.simplefilter("error")
        store.TrixelStore("https://x", tmp_path / "b")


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
        got = sorted(p.name for p in (cache / "REMOTE").iterdir())
        assert got == ["REMOTE_htm.hdf5", "REMOTE_htm_000000.hdf5"]
    finally:
        registry._REGISTRY.pop("REMOTE", None)
