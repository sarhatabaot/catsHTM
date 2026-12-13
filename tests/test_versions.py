"""Noticing that a catalog has changed on the server since it was downloaded."""

from __future__ import annotations

import json
import os
import urllib.request
import warnings

import numpy as np
import pytest

import catsHTM
from catsHTM import files, registry, store, versions
from catsHTM.registry import Catalog

NAME, DIRECTORY, LIST = "VERA", "SURVEY/VERA", "list.euler.checksum._SURVEY_VERA_"
RNG = np.random.default_rng(6)
SKY = np.column_stack([RNG.uniform(0, 2 * np.pi, 800), np.arcsin(RNG.uniform(-1, 1, 800))])


@pytest.fixture(autouse=True)
def _registered():
    registry.register(Catalog(name=NAME, cat_dir=DIRECTORY))
    yield
    registry._REGISTRY.pop(NAME, None)


def _write(parent, value):
    """A catalog of SKY with a column of ``value``s. The index doesn't depend on it."""
    data = np.column_stack([SKY, np.full(len(SKY), value)])
    files.write_catalog(
        parent / DIRECTORY, NAME, data, ["RA", "Dec", "Value"], ["rad", "rad", ""], 4
    )


def _publish(root):
    lines = [f"{versions.checksum(p)}  {p.name}\n" for p in (root / DIRECTORY).iterdir()]
    (root / LIST).write_text("".join(lines))


@pytest.fixture
def server(serve_dir):
    root, base = serve_dir
    _write(root, 1)
    _publish(root)
    return root, base


def _update(root, value, *, publish=True):
    """Put a new version of the catalog on the server."""
    for path in (root / DIRECTORY).iterdir():
        path.unlink()
    _write(root, value)
    if publish:
        _publish(root)


def _new_session():
    for state in (store._compared, store._published, store._unchanged, store._warned_checksum):
        state.clear()
    catsHTM.clear_index_cache()


def _value(i):
    rows = np.atleast_2d(catsHTM.cone_search(NAME, *SKY[i], 5)[0])
    assert len(rows) == 1
    return rows[0, 2]


def _all_values():
    return {_value(i) for i in range(len(SKY))}


NEAR, FAR = 0, int(np.argmin(SKY[:, 1] * np.sign(SKY[0, 1])))  # in different files


@pytest.fixture
def cache(server, tmp_path):
    """Set the server as the only location, and return its folder of downloads."""
    catsHTM.set_locations(server[1], cache_dir=tmp_path / "cache")
    assert _value(NEAR) == 1
    return catsHTM.locate(NAME).directory


def test_a_change_on_the_server_is_noticed(server, cache):
    _update(server[0], 2)  # the index is the same
    _new_session()
    held = sorted(p.name for p in cache.iterdir())
    assert _value(NEAR) == 1  # needs no download, so isn't checked
    for _ in range(2):  # and not only the first time
        with pytest.raises(RuntimeError, match=f"new version of 1 of .*{held[-1]}"):
            _value(FAR)
    with pytest.raises(RuntimeError, match="new version"):
        catsHTM.download_catalog(NAME, progress=False)
    assert sorted(p.name for p in cache.iterdir()) == held

    assert catsHTM.clear_downloads(NAME) == len(held) - 1  # not counting the log
    assert not cache.exists()
    assert _all_values() == {2}


def test_no_change(server, cache):
    _new_session()
    assert _all_values() == {1}
    (server[0] / LIST).unlink()  # e.g. the list is no longer published
    _new_session()
    assert _all_values() == {1}


def test_without_a_list(server, tmp_path):
    (server[0] / LIST).unlink()
    catsHTM.set_locations(server[1], cache_dir=tmp_path / "cache")
    assert _value(NEAR) == 1
    _publish(server[0])  # nothing to compare it with
    _new_session()
    assert _all_values() == {1}


@pytest.mark.parametrize("publish_later", [False, True])
def test_an_out_of_date_list(server, tmp_path, publish_later):
    """As for PGC on wao-data. Files don't match the list, but haven't changed."""
    _update(server[0], 2, publish=False)
    catsHTM.set_locations(server[1], cache_dir=tmp_path / "cache")
    with pytest.warns(UserWarning, match="doesn't match the checksum") as caught:
        assert _value(NEAR) == 2
        assert _value(FAR) == 2
    assert len(caught) == 1
    if publish_later:
        _publish(server[0])
    _new_session()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert _all_values() == {2}
        if not publish_later:
            _update(server[0], 3)
            next(catsHTM.locate(NAME).directory.glob("*00.hdf5")).unlink()  # to be downloaded
            _new_session()
            with pytest.raises(RuntimeError, match="new version"):
                _all_values()


def test_the_list_is_downloaded_once_per_session(server, cache, monkeypatch):
    asked = []
    download = store.TrixelStore._download
    monkeypatch.setattr(
        store.TrixelStore,
        "_download",
        lambda self, url, tmp: (asked.append(url), download(self, url, tmp))[1],
    )
    _new_session()
    _all_values()
    assert sum("checksum" in url for url in asked) == 1


def test_the_log(server, cache):
    log = [json.loads(line) for line in (cache / versions.LOG).read_text().splitlines()]
    assert [entry["file"] for entry in log][:2] == [f"{NAME}_htm.hdf5", f"{NAME}_htmColCell.mat"]
    assert len(log) == 3
    for entry in log:
        assert entry["md5"] == entry["listed"] == versions.checksum(cache / entry["file"])
        assert entry["url"] == f"{server[1]}/{DIRECTORY}/{entry['file']}"


def test_a_damaged_log_is_tolerated(tmp_path):
    (tmp_path / "a").touch()
    versions.log_download(tmp_path / "a", "http://x/a", None)
    with (tmp_path / versions.LOG).open("a") as log:
        log.write('nonsense\n[]\n3\n{"file": "a"}\n{"file": "a", "md5"')
    assert list(versions.downloads(tmp_path)) == ["a"]


def test_clear_downloads_keeps_other_files(tmp_path):
    outside = tmp_path / "outside"
    outside.touch()
    folder = tmp_path / DIRECTORY
    folder.mkdir(parents=True)
    for name in ("downloaded", "mine"):
        (folder / name).touch()
    versions.log_download(folder / "downloaded", "http://x/downloaded", None)
    entry = {"file": "../../outside", "md5": "", "listed": None, "time": ""}
    with (folder / versions.LOG).open("a") as log:
        log.write(json.dumps(entry) + "\n" + json.dumps(entry | {"file": str(outside)}) + "\n")
    assert catsHTM.clear_downloads(NAME, tmp_path) == 1
    assert os.listdir(folder) == ["mine"]
    assert outside.exists()
    assert catsHTM.clear_downloads(NAME, tmp_path) == 0


def test_clear_downloads_leaves_listed_folders_alone(server, tmp_path):
    mine = tmp_path / "mine"
    _write(mine, 5)
    catsHTM.set_locations([mine, server[1]], cache_dir=tmp_path / "cache")
    assert catsHTM.clear_downloads(NAME) == 0
    assert _all_values() == {5}


def test_create_catalog_can_replace_a_download(server, cache):
    parent = cache.parent
    registry.register(Catalog(name=NAME))  # as create_catalog does
    catsHTM.create_catalog(
        SKY, NAME, parent, column_names=["ra", "dec"], coord_units="rad", overwrite=True
    )
    assert not (cache / versions.LOG).exists()


def test_parse_checksums():
    text = f"{'a' * 32}  X_htm.hdf5\n{'b' * 32} *dir/X.mat\r\n<html>\n{'c' * 31}  Y\n"
    assert versions.parse_checksums(text) == {"X_htm.hdf5": "a" * 32, "X.mat": "b" * 32}


def test_a_download_cut_short_is_retried(server, tmp_path, monkeypatch):
    class Response:
        headers = {"Content-Length": "10"}

        def __init__(self, data):
            self.data = data

        __enter__ = lambda self: self  # noqa: E731
        __exit__ = lambda self, *exc: None  # noqa: E731

        def read(self, _n):
            data, self.data = self.data, b""
            return data

    replies = [b"short", b"0123456789"]
    monkeypatch.setattr(urllib.request, "urlopen", lambda *a, **k: Response(replies.pop(0)))
    monkeypatch.setattr(store, "_sleep", lambda _s: None)
    path = store.TrixelStore("http://x", tmp_path / "c").ensure("f")
    assert path.read_bytes() == b"0123456789"
