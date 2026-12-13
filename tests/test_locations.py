"""set_locations() and locate(): catalogs from several folders and servers."""

from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pytest

import catsHTM
from catsHTM import files, locations, registry, store
from catsHTM.registry import Catalog

ARCSEC = np.pi / 180 / 3600


@pytest.fixture(autouse=True)
def _registered():
    names = {"LOCA": "LOCA", "LOCB": "SURVEY/LOCB"}  # LOCB's directory isn't its name
    for name, directory in names.items():
        registry.register(Catalog(name=name, cat_dir=directory))
    yield
    for name in names:
        registry._REGISTRY.pop(name, None)


@pytest.fixture
def asked(monkeypatch):
    """The addresses downloaded."""
    urls = []
    download = store.TrixelStore._download

    def spy(self, url, tmp):
        urls.append(url)
        download(self, url, tmp)

    monkeypatch.setattr(store.TrixelStore, "_download", spy)
    return urls


SKY = np.random.default_rng(5)
SKY = np.column_stack([SKY.uniform(0, 2 * np.pi, 400), np.arcsin(SKY.uniform(-0.99, 0.99, 400))])


def _write(parent, name, value, *, level=2, offset=0.0):
    """A catalog of SKY with a column of ``value``s."""
    data = np.column_stack([SKY + [0, offset], np.full(len(SKY), value)])
    files.write_catalog(
        parent / registry.get(name).directory,
        name,
        data,
        ["RA", "Dec", "Value"],
        ["rad", "rad", ""],
        level,
    )


def _folder(tmp_path, folder):
    path = tmp_path / folder
    path.mkdir(exist_ok=True)
    return path


def _value(name, i=0, **kwargs):
    """The value in the copy of the catalog that a search uses."""
    rows = np.atleast_2d(catsHTM.cone_search(name, *SKY[i], 5, **kwargs)[0])
    assert len(rows) == 1
    return rows[0, 2]


def _contents(folder):
    return {p.relative_to(folder): p.read_bytes() for p in folder.rglob("LOC*") if p.is_file()}


# --- which copy ----------------------------------------------------------------


def test_the_first_folder_wins(tmp_path):
    mine, shared = _folder(tmp_path, "mine"), _folder(tmp_path, "shared")
    _write(mine, "LOCA", 1, level=2)
    _write(shared, "LOCA", 2, level=3)
    _write(shared, "LOCB", 3)
    for order, value in (([mine, shared], 1), ([shared, mine], 2)):
        catsHTM.set_locations(order)
        for i in range(50):
            assert _value("LOCA", i) == value
        assert catsHTM.locate("LOCA") == locations.CatalogLocation("LOCA", order[0] / "LOCA")
        assert _value("LOCB") == 3


@pytest.mark.parametrize("server_first", [False, True])
def test_folder_and_server(serve_dir, tmp_path, server_first):
    root, base = serve_dir
    mine = _folder(tmp_path, "mine")
    _write(mine, "LOCA", 1, level=2)
    _write(root, "LOCA", 2, level=3)
    _write(root, "LOCB", 3)
    before = _contents(mine)
    order = [base, mine] if server_first else [str(mine), base]
    catsHTM.set_locations(order, cache_dir=tmp_path / "cache")
    for i in range(20):
        assert _value("LOCA", i) == (2 if server_first else 1)
        assert _value("LOCB", i) == 3
    assert _contents(mine) == before
    assert catsHTM.locate("LOCB").url == f"{base}/SURVEY/LOCB"
    assert (catsHTM.locate("LOCA").url is None) is not server_first


def test_downloads_go_in_a_folder_for_each_server(serve_dir, tmp_path, asked):
    root, base = serve_dir
    _write(root / "one", "LOCA", 1)
    _write(root / "two", "LOCA", 2)
    cache = tmp_path / "cache"
    host = base.removeprefix("http://").replace(":", "_")
    for path, value in (("one", 1), ("two", 2)):
        catsHTM.set_locations(f"{base}/{path}/", cache_dir=cache)
        assert _value("LOCA") == value
        assert catsHTM.locate("LOCA").directory == cache / host / path / "LOCA"
    n_asked = len(asked)
    catsHTM.set_locations(f"{base}/one", cache_dir=cache)
    assert _value("LOCA") == 1
    assert len(asked) == n_asked  # all in the cache


def test_default_download_folder(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))
    catsHTM.set_locations("https://wao-data.org/catsHTM")
    directory = locations._download_dir("https://wao-data.org/catsHTM")
    assert directory == tmp_path / ".cache/catsHTM/wao-data.org/catsHTM"


@pytest.mark.parametrize("url", ["https://h/../../x", "https://user:secret@h/x"])
def test_download_folder_stays_in_the_cache(tmp_path, url):
    catsHTM.set_locations(url, cache_dir=tmp_path)
    assert locations._download_dir(url) == tmp_path / "h/x"


def test_xmatch_takes_each_catalog_from_its_own_location(serve_dir, tmp_path):
    root, base = serve_dir
    mine, both = _folder(tmp_path, "mine"), _folder(tmp_path, "both")
    _write(mine, "LOCA", 1)
    _write(root, "LOCA", 7, offset=0.1)  # must not be used: it would give no matches
    _write(root, "LOCB", 2, level=3, offset=ARCSEC)
    _write(both, "LOCA", 1)
    _write(both, "LOCB", 2, level=3, offset=ARCSEC)

    def matches(name, **kwargs):
        out = tmp_path / name
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            catsHTM.xmatch_2cats(
                "LOCA", "LOCB", 2, save_results=True, output=str(out), time_it=False, **kwargs
            )
        return (out / "cross-matching_result_full.txt").read_text()

    expected = matches("expected", catalogs_dir=str(both))
    assert len(expected.splitlines()) >= len(SKY)
    catsHTM.set_locations([mine, base], cache_dir=tmp_path / "cache")
    assert matches("got") == expected


def test_sources_match_uses_the_locations(tmp_path):
    _write(tmp_path, "LOCA", 1)
    catsHTM.set_locations(tmp_path)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        catsHTM.sources_match("LOCA", SKY[:1])


def test_catalogs_dir_overrides_the_locations(tmp_path):
    mine, other = _folder(tmp_path, "mine"), _folder(tmp_path, "other")
    _write(mine, "LOCA", 1)
    _write(other, "LOCA", 2)
    catsHTM.set_locations(mine)
    assert _value("LOCA", catalogs_dir=str(other)) == 2
    assert _value("LOCA") == 1


def test_without_locations_searches_use_data(tmp_path, monkeypatch):
    _write(tmp_path / "data", "LOCA", 1)
    _write(_folder(tmp_path, "mine"), "LOCA", 2)
    monkeypatch.chdir(tmp_path)
    assert _value("LOCA") == 1
    assert catsHTM.locate("LOCA").directory == Path("data/LOCA")
    catsHTM.set_locations("mine")
    assert _value("LOCA") == 2
    catsHTM.set_locations([])
    assert _value("LOCA") == 1


def test_a_relative_folder_survives_chdir(tmp_path, monkeypatch):
    _write(_folder(tmp_path, "mine"), "LOCA", 1)
    monkeypatch.chdir(tmp_path)
    catsHTM.set_locations(["mine"])
    monkeypatch.chdir(tmp_path / "mine")
    assert _value("LOCA") == 1


# --- failures ------------------------------------------------------------------


def test_a_missing_file_is_not_taken_from_the_next_location(serve_dir, tmp_path):
    root, base = serve_dir
    mine = _folder(tmp_path, "mine")
    _write(mine, "LOCA", 1)
    _write(root, "LOCA", 1)
    for path in (mine / "LOCA").glob("*_htm_*.hdf5"):
        path.unlink()
    catsHTM.set_locations([mine, base], cache_dir=tmp_path / "cache")
    with pytest.raises(FileNotFoundError, match=f"{mine}.*incomplete"):
        _value("LOCA")


def test_a_server_that_does_not_answer_is_an_error(tmp_path, monkeypatch):
    monkeypatch.setattr(store, "_sleep", lambda _s: None)

    def refuse(self, url, tmp):
        raise ConnectionError("down")

    monkeypatch.setattr(store.TrixelStore, "_download", refuse)
    _write(tmp_path, "LOCA", 1)
    catsHTM.set_locations(["http://localhost:1", tmp_path], cache_dir=tmp_path / "cache")
    for use in (lambda: _value("LOCA"), lambda: catsHTM.locate("LOCA")):
        with pytest.raises(RuntimeError, match="fetch failed.*localhost:1"):
            use()


def test_a_folder_that_goes_away_is_an_error(tmp_path):
    mine, other = _folder(tmp_path, "mine"), _folder(tmp_path, "other")
    _write(other, "LOCA", 2)
    catsHTM.set_locations([mine, other])
    mine.rmdir()
    with pytest.raises(FileNotFoundError, match="mine is not a folder"):
        _value("LOCA")


def test_a_catalog_in_no_location(serve_dir, tmp_path, asked):
    _, base = serve_dir
    catsHTM.set_locations([tmp_path, base], cache_dir=tmp_path / "cache")
    for _ in range(3):
        with pytest.raises(FileNotFoundError, match=f"'LOCA' in any.*{tmp_path}, {base}"):
            _value("LOCA")
    assert len(asked) == 1  # the server isn't asked again and again


def test_locate_without_the_catalog(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(FileNotFoundError, match="no catalog 'LOCA'"):
        catsHTM.locate("LOCA")


def test_mirror_root_conflicts_with_locations(tmp_path):
    _write(tmp_path, "LOCA", 1)
    catsHTM.set_locations(tmp_path)
    with pytest.raises(ValueError, match="mirror_root"):
        _value("LOCA", fetch=True, mirror_root="https://m.example")


def test_bad_locations_leave_the_list_alone(tmp_path):
    _write(tmp_path, "LOCA", 1)
    catsHTM.set_locations(tmp_path)
    with pytest.raises(FileNotFoundError, match="absent is not a folder"):
        catsHTM.set_locations([tmp_path / "absent"])
    for bad in ("s3://bucket/catsHTM", "https://"):
        with pytest.raises(ValueError, match="not a folder or"):
            catsHTM.set_locations(bad)
    assert _value("LOCA") == 1


# --- whole-catalog downloads ---------------------------------------------------


def test_download_catalog_from_a_location(serve_dir, tmp_path):
    root, base = serve_dir
    _write(root, "LOCB", 3)
    catsHTM.set_locations([tmp_path, base], cache_dir=tmp_path / "cache")
    n_files = catsHTM.download_catalog("LOCB", progress=False)
    copy = catsHTM.locate("LOCB").directory
    assert _contents(copy) == _contents(root / "SURVEY" / "LOCB")
    assert len(_contents(copy)) == n_files


def test_download_catalog_that_is_in_a_folder(tmp_path):
    _write(tmp_path, "LOCA", 1)
    catsHTM.set_locations(tmp_path)
    with pytest.raises(ValueError, match="nothing to download"):
        catsHTM.download_catalog("LOCA", progress=False)
