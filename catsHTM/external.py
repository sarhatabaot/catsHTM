"""Write a catalog that does not fit in memory, by external sorting.

A trixel's sources can be anywhere in the input, so none can be written before all of
it has been read. Each chunk of input is therefore sorted by trixel and saved to disk
as a "run". The catalog is then written a batch of consecutive trixels at a time;
since the runs are sorted, a batch is one contiguous slice of each.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np

from . import files, htm

_DEC = 1
_SORT_BYTES = 40  # working memory per row of a batch, besides the row itself


def write_catalog(directory, name, chunks, level, scratch, max_bytes) -> None:
    """Like ``files.write_catalog``, from an iterator of ``Sources``.

    ``level`` may be "auto". ``scratch`` is an empty directory for the runs, which the
    caller removes. ``max_bytes`` limits a batch, though a trixel is never split.
    """
    directory, scratch = Path(directory), Path(scratch)
    fine = htm.MAX_AUTO_LEVEL if level == "auto" else level
    names, units, counts, n_runs = _write_runs(chunks, scratch, fine)

    total = int(counts.sum())
    if level == "auto":
        level = htm.choose_level(total)
    # A trixel's number within its round is its father's times four, plus 0 to 3. So
    # the numbers of its descendants at the fine level share their leading bits.
    descendants = 4 ** (fine - level)
    counts = counts.reshape(-1, descendants).sum(axis=1)

    directory.mkdir(parents=True, exist_ok=True)
    size, free = total * len(names) * 8, shutil.disk_usage(directory).free
    if size > free:
        raise OSError(f"the catalog needs {size / 1e9:.1f} GB, but {free / 1e9:.1f} GB is free")
    runs = [_open_run(scratch, i) for i in range(n_runs)]
    batch_rows = max(1, int(max_bytes // (len(names) * 8 + _SORT_BYTES)))
    with files.TrixelWriter(directory, name) as writer:
        for first, stop in _batches(counts, batch_rows):
            _write_batch(writer, runs, first, stop, counts, descendants, level)
    files.write_index(directory, name, level, counts.astype(float))
    files.write_colcell(directory, name, names, units)


def _run_paths(scratch, i):
    return scratch / f"{i}-rows.npy", scratch / f"{i}-leaves.npy"


def _open_run(scratch, i):
    return tuple(np.load(path, mmap_mode="r") for path in _run_paths(scratch, i))


def _write_runs(chunks, scratch, level):
    """Save each chunk sorted by leaf. Returns the column names and units, the number
    of sources in each leaf, and the number of runs."""
    assign = htm.Assigner(level)
    counts = np.zeros(htm.leaf_count(level), dtype=np.int64)
    n_runs = 0
    for sources in chunks:
        data, names, units = sources.data, sources.names, sources.units
        leaves = assign(data[:, 0], data[:, _DEC]) - htm.first_node(level)
        order = np.lexsort((data[:, _DEC], leaves))
        leaves = leaves[order].astype(np.int32)
        counts += np.bincount(leaves, minlength=len(counts))
        rows_path, leaves_path = _run_paths(scratch, n_runs)
        np.save(rows_path, data[order])
        np.save(leaves_path, leaves)
        n_runs += 1
        del sources, data, order, leaves  # before the next chunk is read
    return names, units, counts, n_runs


def _batches(counts, batch_rows):
    """Split the leaves into ranges ``[first, stop)`` of at most ``batch_rows`` sources,
    or a single leaf if it alone has more. Empty leaves may be left out."""
    occupied = np.flatnonzero(counts)
    end = np.cumsum(counts[occupied])
    i, done = 0, 0
    while i < len(occupied):
        j = max(i + 1, int(np.searchsorted(end, done + batch_rows, side="right")))
        yield int(occupied[i]), int(occupied[j - 1]) + 1
        i, done = j, end[j - 1]


def _write_batch(writer, runs, first, stop, counts, descendants, level):
    n_rows = int(counts[first:stop].sum())
    rows = np.empty((n_rows, runs[0][0].shape[1]))
    leaves = np.empty(n_rows, dtype=np.int64)
    filled = 0
    for run_rows, run_leaves in runs:
        a, b = np.searchsorted(run_leaves, [first * descendants, stop * descendants])
        part = slice(filled, filled + b - a)
        rows[part] = run_rows[a:b]
        leaves[part] = run_leaves[a:b] // descendants
        filled = part.stop
    assert filled == n_rows

    order = np.lexsort((rows[:, _DEC], leaves))
    start = 0
    for leaf in range(first, stop):
        if count := int(counts[leaf]):
            writer.write(leaf + htm.first_node(level), rows[order[start : start + count]])
            start += count
