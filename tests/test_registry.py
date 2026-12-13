"""Catalog registry unit tests (DESIGN.md §5, Phase 1)."""

from __future__ import annotations

import warnings

import pytest

from catsHTM import registry
from catsHTM.registry import Catalog


def test_builtin_legacy_alias():
    # A legacy get_CatDir alias survived the move to the registry.
    assert registry.catalog_dir("TMASS") == "2MASS"
    assert registry.ncat_in_file("TMASS") == 100
    assert registry.columns("TMASS") is None


def test_builtin_science_catalogs_have_column_maps():
    for name in ("GLADEplus", "GAIAEDR3", "WISE"):
        cols = registry.columns(name)
        assert cols is not None and cols["ra"] == 0 and cols["dec"] == 1
    # the marshal-validated GLADE+ payload columns
    assert registry.columns("GLADEplus")["z_helio"] == 22
    assert registry.columns("GLADEplus")["d_l"] == 27


def test_directory_defaults_to_name():
    assert Catalog(name="FOO").directory == "FOO"
    assert Catalog(name="FOO", cat_dir="a/b").directory == "a/b"


def test_unknown_name_synthesizes_default_with_one_time_warning():
    registry._warned_unknown.discard("NOPE")
    with pytest.warns(UserWarning, match="not registered"):
        assert registry.catalog_dir("NOPE") == "NOPE"
    # warned only once
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert registry.ncat_in_file("NOPE") == 100


def test_register_and_override():
    try:
        registry.register(
            Catalog(name="MYCAT", cat_dir="my/dir", ncat_in_file=50, columns={"ra": 0, "dec": 1})
        )
        assert registry.catalog_dir("MYCAT") == "my/dir"
        assert registry.ncat_in_file("MYCAT") == 50
        # replace_existing=False on a taken name raises
        with pytest.raises(ValueError):
            registry.register(Catalog(name="MYCAT"), replace_existing=False)
    finally:
        registry._REGISTRY.pop("MYCAT", None)  # no public unregister; clean up directly


def test_register_rejects_non_catalog():
    with pytest.raises(TypeError):
        registry.register({"name": "bad"})


def test_load_plugins_registers_good_and_survives_broken(monkeypatch):
    class FakeEP:
        def __init__(self, name, fn):
            self.name = name
            self._fn = fn

        def load(self):
            return self._fn

    def good_plugin():
        return [Catalog(name="PLUGINCAT", cat_dir="plug/dir")]

    def broken_plugin():
        raise RuntimeError("boom")

    monkeypatch.setattr(
        registry,
        "entry_points",
        lambda group=None: [FakeEP("good", good_plugin), FakeEP("broken", broken_plugin)],
    )
    try:
        with pytest.warns(UserWarning, match="failed to load"):
            registry._load_plugins()
        assert registry.catalog_dir("PLUGINCAT") == "plug/dir"
    finally:
        registry._REGISTRY.pop("PLUGINCAT", None)


@pytest.mark.parametrize(
    ("name", "directory"),
    [
        ("GAIADR3", "GAIA/DR3"),
        ("GAIADR3var", "GAIA/DR3var"),
        ("GAIADR3spec", "GAIA/DR3spec"),
        ("QSO1M", "QSO/Flesch2021"),
        ("GLADEp", "GLADE/v1"),
        ("LoTSS_DR3", "LOFAR"),
        ("WDEDR3maincat", "WD/WDEDR3v1"),
        ("AAVSO_VSX", "AAVSO_VSX"),
        ("NEDz", "NED/20260512"),
    ],
)
def test_wao_data_catalogs_are_built_in(name, directory):
    # Their folders on wao-data differ from their names, or they would warn as unknown.
    assert registry.is_registered(name)
    assert registry.catalog_dir(name) == directory
