"""create_catalog from a sequence of tables: same catalog, less memory."""

from __future__ import annotations

import os
import shutil
import tracemalloc
import warnings
import weakref
from collections import namedtuple
from itertools import pairwise

import h5py
import numpy as np
import pandas as pd
import pytest
from astropy.table import Table

import catsHTM
from catsHTM import catalog_input, external, htm, registry


@pytest.fixture(autouse=True)
def _setup(monkeypatch):
    # These small catalogs need no finer level, and its triangles take a second to make.
    monkeypatch.setattr(htm, "MAX_AUTO_LEVEL", 7)
    before = registry.all_catalogs()
    yield
    registry._REGISTRY.clear()
    registry._REGISTRY.update(before)


def sky(n, seed=0):
    """Random sources; half of them crowded into one spot."""
    rng = np.random.default_rng(seed)
    ra, dec = rng.uniform(0, 360, n), np.degrees(np.arcsin(rng.uniform(-1, 1, n)))
    crowd = n // 2
    ra[:crowd], dec[:crowd] = rng.normal(83, 0.5, crowd), rng.normal(-5, 0.5, crowd)
    return pd.DataFrame({"ra": ra, "dec": dec, "id": np.arange(n, dtype=float)})


def pieces(table, size):
    for start in range(0, len(table), size):
        yield table.iloc[start : start + size]


def create(out, data, **kwargs):
    return catsHTM.create_catalog(data, "CAT", out, coord_units="deg", **kwargs)


def contents(directory):
    """Everything in a catalog's HDF5 files, and the bytes of the others."""
    found = {}
    for path in directory.iterdir():
        if path.suffix != ".hdf5":
            found[path.name] = path.read_bytes()[128:]  # a .mat header holds the time
            continue
        with h5py.File(path) as file:
            for key in file:
                attrs = sorted(file[key].attrs.items())
                found[path.name, key] = (file[key].dtype, file[key][()].tobytes(), str(attrs))
    return found


# --- the same catalog -------------------------------------------------------


@pytest.mark.parametrize("level", ["auto", 1, 5, 7])
@pytest.mark.parametrize("size", [40, 5000])
@pytest.mark.parametrize("rows_per_batch", [1, 50, 10**9])
def test_same_as_building_at_once(tmp_path, level, size, rows_per_batch):
    table = sky(800)
    whole = create(tmp_path / "whole", table, htm_level=level)
    memory = rows_per_batch * (3 * 8 + external._SORT_BYTES) / 1e9
    parts = create(tmp_path / "parts", pieces(table, size), htm_level=level, max_memory_gb=memory)
    assert contents(parts) == contents(whole)


@pytest.mark.parametrize("level", ["auto", 1, 6])
@pytest.mark.parametrize("workers", [2, 5])
def test_same_with_several_workers(tmp_path, level, workers):
    table = sky(3000)
    whole = create(tmp_path / "whole", table, htm_level=level)
    parts = create(tmp_path / "parts", pieces(table, 70), htm_level=level, workers=workers)
    assert contents(parts) == contents(whole)


def test_chunks_of_one_row(tmp_path):
    table = sky(40)
    whole = create(tmp_path / "whole", table)
    parts = create(tmp_path / "parts", pieces(table, 1), max_memory_gb=1e-9)
    assert contents(parts) == contents(whole)


def test_automatic_level_counts_every_chunk(tmp_path, monkeypatch):
    monkeypatch.setattr(htm, "_AUTO_MAX_SOURCES", 1)
    table = sky(3000)  # above one source per leaf of level 5, below level 6
    assert htm.choose_level(len(table)) == 6
    parts = create(tmp_path / "parts", pieces(table, 100))
    with h5py.File(parts / "CAT_htm.hdf5") as file:
        assert file["CAT_HTM"].shape[1] == htm.node_count(6)
    assert contents(parts) == contents(create(tmp_path / "whole", table))


@pytest.mark.parametrize("make", [list, tuple, iter])
def test_kinds_of_sequence(tmp_path, make):
    table = sky(100)
    whole = create(tmp_path / "whole", table)
    assert contents(create(tmp_path / "parts", make(list(pieces(table, 30))))) == contents(whole)


def test_kinds_of_chunk(tmp_path):
    table = sky(90)
    whole = create(tmp_path / "whole", table)
    arrays = [chunk.to_numpy() for chunk in pieces(table, 30)]
    tables = [Table.from_pandas(chunk) for chunk in pieces(table, 30)]
    names = list(table.columns)
    made = create(tmp_path / "arrays", arrays, column_names=names)
    assert contents(made) == contents(whole)
    assert contents(create(tmp_path / "tables", tables)) == contents(whole)


def test_read_csv_in_chunks(tmp_path):
    table = sky(500)
    table.to_csv(tmp_path / "t.csv", index=False)
    whole = create(tmp_path / "whole", pd.read_csv(tmp_path / "t.csv"))
    with pd.read_csv(tmp_path / "t.csv", chunksize=90) as chunks:
        assert contents(create(tmp_path / "parts", chunks)) == contents(whole)


def test_cone_search(tmp_path):
    table = sky(500)
    create(tmp_path, pieces(table, 60), max_memory_gb=1e-5)
    for ra, dec, i in table.to_numpy():
        cat, *_ = catsHTM.cone_search(
            "CAT", np.radians(ra), np.radians(dec), 0.01, catalogs_dir=str(tmp_path)
        )
        assert i in cat[:, 2]


def test_empty_chunks_are_skipped(tmp_path):
    table = sky(50)
    whole = create(tmp_path / "whole", table)
    parts = [table[:0], table[:20], table[:0], table[20:], table[:0]]
    assert contents(create(tmp_path / "parts", parts)) == contents(whole)


# --- columns ----------------------------------------------------------------


def test_columns_in_another_order(tmp_path):
    table = sky(60).assign(mag=1.5)
    whole = create(tmp_path / "whole", table)
    parts = [table[:30], table[30:][["mag", "dec", "id", "ra"]]]
    assert contents(create(tmp_path / "parts", parts)) == contents(whole)


def test_column_missing_in_one_chunk(tmp_path):
    with pytest.raises(ValueError, match=r"chunk 2: its columns \(ra, dec\) differ"):
        create(tmp_path / "out", [sky(10), sky(10)[["ra", "dec"]]])
    assert os.listdir(tmp_path / "out") == []


def test_column_that_turns_into_text(tmp_path):
    text = sky(10).assign(id=["x"] * 10)
    with pytest.warns(UserWarning, match="dropped"):
        with pytest.raises(ValueError, match="chunk 2: not numeric, but .*: id"):
            create(tmp_path, [sky(10), text])


def test_text_column_that_turns_into_numbers_stays_dropped(tmp_path):
    first = sky(10).assign(id=["x"] * 10)
    with pytest.warns(UserWarning, match="dropped .*: id"):
        path = create(tmp_path, [first, sky(10, seed=1)])
    with h5py.File(next(path.glob("CAT_htm_*.hdf5"))) as file:
        assert next(iter(file.values())).shape[0] == 2


def test_units_that_differ(tmp_path):
    chunks = [Table.from_pandas(sky(10)) for _ in range(2)]
    chunks[0]["id"].unit, chunks[1]["id"].unit = "m", "s"
    with pytest.raises(ValueError, match="chunk 2: its units"):
        create(tmp_path, chunks)


def test_each_warning_is_given_once_and_points_at_the_caller(tmp_path):
    table = sky(100).assign(label="x", big=2**60)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        create(tmp_path, pieces(table, 10))
    assert sorted(str(w.message).split()[1] for w in caught) == ["dropped", "integers"]
    assert {w.filename for w in caught} == {__file__}


# --- failures ---------------------------------------------------------------


@pytest.mark.parametrize(
    ("data", "error", "match"),
    [
        ([], ValueError, "no rows"),
        ([sky(10)[:0]], ValueError, "no rows"),
        ([[1, 2]], TypeError, "chunk 1: .* not list"),
        ("table.csv", TypeError, "not str"),
        ({"ra": [1], "dec": [2]}, TypeError, "not dict"),
        (5, TypeError, "not int"),
    ],
)
def test_bad_input_leaves_nothing_behind(tmp_path, data, error, match):
    with pytest.raises(error, match=match):
        create(tmp_path / "out", data)
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("memory", [0, -1, float("nan")])
def test_bad_memory_limit(tmp_path, memory):
    with pytest.raises(ValueError, match="max_memory_gb"):
        create(tmp_path, [sky(10)], max_memory_gb=memory)


@pytest.mark.parametrize("workers", [0, -1, 1.5, "all", True])
def test_bad_workers(tmp_path, workers):
    with pytest.raises(ValueError, match="workers must be"):
        create(tmp_path, [sky(10)], workers=workers)


@pytest.mark.parametrize("stage", ["chunk", "sort", "write"])
def test_failure_of_a_worker(tmp_path, monkeypatch, stage):
    before = contents(create(tmp_path, sky(20)))

    def boom(*args):
        raise RuntimeError("no luck")

    def chunks():
        yield from pieces(sky(500), 100)
        if stage == "chunk":
            boom()

    if stage == "sort":
        monkeypatch.setattr(external, "_write_run", boom)
    if stage == "write":  # in another process, so by way of what it is given
        split = external._split
        monkeypatch.setattr(external, "_split", lambda *a: [(0, "x"), *split(*a)])
    with pytest.raises(RuntimeError, match="slice indices" if stage == "write" else "no luck"):
        create(tmp_path, chunks(), workers=3, overwrite=True)
    assert contents(tmp_path / "CAT") == before
    assert os.listdir(tmp_path) == ["CAT"]


@pytest.mark.parametrize("stage", ["chunk", "bad row", "write", "full disk"])
def test_failure_leaves_the_old_catalog(tmp_path, monkeypatch, stage):
    before = contents(create(tmp_path, sky(20)))
    bad = sky(20).assign(dec=99.0) if stage == "bad row" else sky(20)

    def chunks():
        yield sky(20)
        if stage == "chunk":
            raise RuntimeError("connection lost")
        yield bad

    if stage == "write":
        monkeypatch.setattr(external, "_write_batch", lambda *a: 1 / 0)
    if stage == "full disk":
        usage = namedtuple("usage", "total used free")
        monkeypatch.setattr(shutil, "disk_usage", lambda path: usage(1, 1, 1))
    error, match = {
        "chunk": (RuntimeError, "^connection lost"),
        "bad row": (ValueError, "chunk 2: .*beyond 90 degrees"),
        "write": (ZeroDivisionError, "division"),
        "full disk": (OSError, "the catalog needs .* GB is free"),
    }[stage]
    with pytest.raises(error, match=match):
        create(tmp_path, chunks(), overwrite=True)
    assert contents(tmp_path / "CAT") == before
    assert os.listdir(tmp_path) == ["CAT"]


# --- memory -----------------------------------------------------------------


def test_memory_does_not_grow_with_the_number_of_chunks(tmp_path, monkeypatch):
    n, columns = 50_000, 20
    chunk_bytes = n * columns * 8

    def watcher():
        previous = []

        def watch(array):
            """The array before must be gone by the time there is a new one."""
            assert not any(ref() is not None for ref in previous)
            previous[:] = [weakref.ref(array)]

        return watch

    def peak(n_chunks):
        watch, watch_clean, clean = watcher(), watcher(), catalog_input.clean

        def watched_clean(*args, **kwargs):
            sources = clean(*args, **kwargs)
            watch_clean(sources.data)
            return sources

        def chunks():
            for seed in range(n_chunks):
                data = np.random.default_rng(seed).uniform(0, 1, (n, columns))
                data[:, 0] *= 360
                data[:, 1] = np.degrees(np.arcsin(2 * data[:, 1] - 1))
                watch(data)
                yield data
                del data

        names = ["ra", "dec", *(f"c{i}" for i in range(columns - 2))]
        out = tmp_path / str(n_chunks)
        tracemalloc.start()
        with monkeypatch.context() as patch:
            patch.setattr(catalog_input, "clean", watched_clean)
            create(out, chunks(), htm_level=3, column_names=names, max_memory_gb=chunk_bytes / 4e9)
        used = tracemalloc.get_traced_memory()[1]
        tracemalloc.stop()
        return used

    assert peak(8) < peak(2) + chunk_bytes / 2


def test_batches_respect_the_limit():
    rng = np.random.default_rng(0)
    counts = rng.integers(0, 10, 500) * (rng.random(500) < 0.5)
    counts[100] = 70  # more than a batch by itself
    previous, covered = 0, 0
    for first, stop in external._batches(counts, 25):
        assert first >= previous
        rows = counts[first:stop].sum()
        assert 0 < rows <= 25 or stop == first + 1 == 101
        previous, covered = stop, covered + rows
    assert covered == counts.sum()


@pytest.mark.parametrize("level", [1, 4, 7])
@pytest.mark.parametrize("workers", [1, 2, 7, 1000])
def test_workers_share_out_the_sky(level, workers):
    rng = np.random.default_rng(0)
    counts = rng.integers(0, 10, htm.leaf_count(level))
    counts[0] = 100_000
    parts = external._split(counts, level, 20, workers)
    assert len(parts) <= workers
    assert parts[0][0] == 0 and parts[-1][1] == len(counts)
    for (_, stop), (first, _) in pairwise(parts):
        assert stop == first
        assert (first + htm.first_node(level)) % 100 == 0  # a new file
