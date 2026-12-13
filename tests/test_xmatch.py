"""Cross-matching tests.

`match_cats` (the in-memory matcher) is tested directly. `xmatch_2cats` is compared
with a brute-force match over multi-level catalogs written by `catsHTM.builder`, and
smoke-tested over the minimal single-level fixtures of `synthcat`.
"""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest
from synthcat import write_catshtm

import catsHTM
from catsHTM import celestial, files, registry
from catsHTM.registry import Catalog


def test_match_cats_finds_and_misses():
    """Unit-test the core matcher directly (no HTM / no files): given a
    declination-sorted catalog and a reference source, match_cats reports the
    nearest counterpart within the radius, and nothing when out of range."""
    # col 0 = RA, col 1 = Dec, radians; three sources ~206 arcsec apart in dec
    cat = np.array([[0.5, 0.000], [0.5, 0.001], [0.5, 0.002]])

    # a reference source coinciding with cat[1]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # PA is NaN at zero separation; unused here
        vec, res, ind_min = catsHTM.match_cats(
            cat, np.array([[0.5, 0.001]]), Radius=10, RadiusUnits="arcsec"
        )
    assert vec["Nfound"][0] == 1
    assert math.degrees(vec["MinDist"][0]) * 3600 == pytest.approx(0.0, abs=1e-6)
    assert ind_min[0] == 1  # points at cat[1]
    assert len(res) == 1 and res[0]["IndRef"] == 0 and int(res[0]["IndCat"][0]) == 1

    # a reference source far from every catalog source: no match
    vec2, res2, ind2 = catsHTM.match_cats(cat, np.array([[0.5, 0.5]]), Radius=10)
    assert vec2["Nfound"][0] == 0
    assert res2 == []
    assert np.isnan(ind2).all()


@pytest.mark.usefixtures("suppress_whitelist_warning")
def test_xmatch_2cats_runs_on_synthetic_catalogs(tmp_path):
    write_catshtm(tmp_path, "CATA", {5: 1.0})
    write_catshtm(tmp_path, "CATB", {5: 2.0})
    for name in ("CATA", "CATB"):
        registry.register(Catalog(name=name))
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result = catsHTM.xmatch_2cats(
                "CATA",
                "CATB",
                catalogs_dir=str(tmp_path),
                Search_radius=5,
                save_results=False,
                Verbose=False,
            )
        assert result is None  # the no-save path returns None; the point is it ran
    finally:
        registry._REGISTRY.pop("CATA", None)
        registry._REGISTRY.pop("CATB", None)


@pytest.mark.usefixtures("suppress_whitelist_warning")
def test_xmatch_2cats_fetches_both_catalogs(serve_dir, tmp_path):
    """xmatch_2cats(fetch=True) downloads each catalog's index, .mat and covering
    trixel(s) into an empty cache from the mirror."""
    root, base = serve_dir
    write_catshtm(root, "CATA", {5: 1.0})  # includes the .mat (xmatch needs it)
    write_catshtm(root, "CATB", {5: 2.0})
    for name in ("CATA", "CATB"):
        registry.register(Catalog(name=name))
    cache = tmp_path / "cache"
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            catsHTM.xmatch_2cats(
                "CATA",
                "CATB",
                catalogs_dir=str(cache),
                Search_radius=5,
                save_results=False,
                Verbose=False,
                time_it=False,
                fetch=True,
                mirror_root=base,
                verify_tls=True,
            )
        for name in ("CATA", "CATB"):
            got = sorted(p.name for p in (cache / name).glob(f"{name}*"))
            assert got == [f"{name}_htm.hdf5", f"{name}_htmColCell.mat", f"{name}_htm_000000.hdf5"]
    finally:
        registry._REGISTRY.pop("CATA", None)
        registry._REGISTRY.pop("CATB", None)


def test_match_cats_single_source_catalog():
    """Issue #12: a one-row catalog is searched like any other."""
    ref = np.array([[0.5, 0.5], [0.5, 0.6], [0.5, 0.4]])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # PA is NaN at zero separation; unused here
        vec, res, ind_min = catsHTM.match_cats(np.array([[0.5, 0.5]]), ref, Radius=2)
    assert vec["Nfound"].tolist() == [1, 0, 0]
    assert ind_min[0] == 0 and np.isnan(ind_min[1:]).all()
    assert [r["IndRef"] for r in res] == [0]


def test_match_cats_empty_catalog():
    vec, res, ind_min = catsHTM.match_cats(np.empty((0, 2)), np.array([[0.5, 0.5]]), Radius=2)
    assert vec["Nfound"].tolist() == [0]
    assert res == [] and np.isnan(ind_min).all()


def test_htm_search_cone_descends_a_multi_level_tree():
    """Issue #10: nodes hold their sons in an array, which cannot be compared to []."""
    from catsHTM import htm

    level = 3
    table = htm.build_index(level, np.zeros(htm.leaf_count(level))).astype(float)
    tree = [
        {
            "son": [] if np.isnan(row[2]) else row[2:6],
            "PolesCoo": row[6:12].reshape(3, 2),
        }
        for row in table
    ]
    rng = np.random.default_rng(0)
    ra, dec = rng.uniform(0, 2 * np.pi, 50), np.arcsin(rng.uniform(-1, 1, 50))
    for r, d, leaf in zip(ra, dec, htm.assign(ra, dec, level), strict=True):
        found = celestial.htm_search_cone(tree, r, d, 1e-9, Ind=[])
        assert catsHTM.simplify3(found) == [leaf]


def run_xmatch(root, cat1, cat2, level1, level2, radius):
    """Cross-match two `[sources, (ra, dec)]` arrays; return {row of cat1: row of cat2}."""
    out = root / "out"
    out.mkdir()
    for name, cat, level in (("CATA", cat1, level1), ("CATB", cat2, level2)):
        data = np.column_stack([cat, np.arange(len(cat))])
        files.write_catalog(root / name, name, data, ["RA", "Dec", "Id"], ["rad", "rad", ""], level)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        catsHTM.xmatch_2cats(
            "CATA", "CATB", radius, catalogs_dir=str(root), save_results=True, output=str(out)
        )
    result = out / "cross-matching_result_full.txt"
    if not result.exists():
        return {}
    rows = np.loadtxt(result, delimiter=",", ndmin=2)
    pairs = dict(rows[:, [2, 5]].astype(int).tolist())
    assert len(pairs) == len(rows)  # no source of cat1 is listed twice
    return pairs


def brute_force(cat1, cat2, radius):
    dist = celestial.sphere_distance_fast(
        cat1[:, None, 0], cat1[:, None, 1], cat2[:, 0], cat2[:, 1]
    )
    nearest = dist.argmin(axis=1)
    return {i: int(k) for i, k in enumerate(nearest) if dist[i, k] <= math.radians(radius / 3600)}


@pytest.mark.usefixtures("suppress_whitelist_warning")
@pytest.mark.parametrize("match", [0, 1, 2])
def test_xmatch_2cats_matches_any_row(tmp_path, match):
    """Issue #11: row 1 was taken for the "no match" marker."""
    cat2 = np.array([[0.5, 0.49], [0.5, 0.50], [0.5, 0.51]])
    unmatched = [0.6, 0.30]
    cat1 = np.array([unmatched, cat2[match]])
    assert run_xmatch(tmp_path, cat1, cat2, 1, 1, radius=2) == {1: match}


def make_sky():
    """Two catalogs with 1000 pairs 1 arcsec apart, and the expected matches."""
    rng = np.random.default_rng(1)

    def sky(n):
        return np.column_stack([rng.uniform(0, 2 * np.pi, n), np.arcsin(rng.uniform(-1, 1, n))])

    cat1 = sky(2000)
    counterparts = cat1[:1000] + np.radians([0, 1 / 3600])
    cat2 = rng.permutation(np.vstack([counterparts, sky(2000)]))
    expected = brute_force(cat1, cat2, radius=2)
    assert len(expected) == 1000
    return cat1, cat2, expected


@pytest.mark.usefixtures("suppress_whitelist_warning")
@pytest.mark.parametrize(("level1", "level2"), [(1, 1), (3, 3), (4, 2), (2, 4)])
def test_xmatch_2cats_matches_brute_force(tmp_path, level1, level2):
    cat1, cat2, expected = make_sky()
    assert run_xmatch(tmp_path, cat1, cat2, level1, level2, radius=2) == expected


@pytest.mark.usefixtures("suppress_whitelist_warning")
def test_xmatch_2cats_does_not_build_the_whole_tree(tmp_path, monkeypatch):
    """htm_build takes minutes and gigabytes at level 10; the corners are enough."""

    def fail(*args, **kwargs):
        raise AssertionError("xmatch_2cats called celestial.htm_build")

    monkeypatch.setattr(celestial, "htm_build", fail)
    cat1, cat2, expected = make_sky()
    assert run_xmatch(tmp_path, cat1, cat2, 5, 3, radius=2) == expected


@pytest.mark.usefixtures("suppress_whitelist_warning")
def test_xmatch_2cats_wide_radius_across_trixel_edges(tmp_path):
    cat1, cat2, _ = make_sky()
    radius = 7200  # 2 deg: many of the nearest sources lie in another trixel
    expected = brute_force(cat1, cat2, radius)
    assert run_xmatch(tmp_path, cat1, cat2, 3, 2, radius) == expected


@pytest.mark.usefixtures("suppress_whitelist_warning")
def test_xmatch_2cats_source_beyond_the_dec_of_the_corners(tmp_path, capsys):
    """Issue #13: a trixel's curved sides reach past the Dec of its corners."""
    target = [139.6, 73.24]
    others = [[139.6, dec] for dec in np.linspace(60, 73, 34)]
    cat1, cat2 = np.radians([target]), np.radians([*others, target])
    assert run_xmatch(tmp_path, cat1, cat2, 3, 3, radius=2) == {0: 34}
    assert "must be empty of sources" not in capsys.readouterr().out
