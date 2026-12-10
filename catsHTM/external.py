"""Write a catalog that does not fit in memory, by external sorting.

A trixel's sources can be anywhere in the input, so none can be written before all of
it has been read. Each chunk of input is therefore sorted by trixel and saved to disk
as a "run". The catalog is then written a batch of consecutive trixels at a time;
since the runs are sorted, a batch is one contiguous slice of each.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
import threading
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from . import files, htm

_DEC = 1
_SORT_BYTES = 40  # working memory per row of a batch, besides the row itself
_TRIXEL_COST = 100_000  # writing a trixel takes as long as this many bytes more


def write_catalog(directory, name, chunks, level, scratch, max_bytes, workers=1) -> None:
    """Like ``files.write_catalog``, from an iterator of ``Sources``.

    ``level`` may be "auto". ``scratch`` is an empty directory for the runs, which the
    caller removes. ``max_bytes`` limits the batches in memory, though a trixel is
    never split. ``workers`` is how many runs to sort, and parts of the sky to write,
    at the same time.
    """
    directory, scratch = Path(directory), Path(scratch)
    fine = htm.MAX_AUTO_LEVEL if level == "auto" else level
    names, units, counts, n_runs = _write_runs(chunks, scratch, fine, workers)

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
    np.save(scratch / "counts.npy", counts)
    batch_rows = max(1, int(max_bytes // workers // (len(names) * 8 + _SORT_BYTES)))
    parts = _split(counts, level, len(names), workers)
    jobs = [
        (str(directory), name, str(scratch), n_runs, level, descendants, batch_rows, *part)
        for part in parts
    ]
    if len(jobs) == 1:
        _write_part(*jobs[0])
    else:
        _run_processes(jobs)
    files.write_index(directory, name, level, counts.astype(float))
    files.write_colcell(directory, name, names, units)


def _run_paths(scratch, i):
    return scratch / f"{i}-rows.npy", scratch / f"{i}-leaves.npy"


def _write_runs(chunks, scratch, level, workers):
    """Save each chunk sorted by leaf. Returns the column names and units, the number
    of sources in each leaf, and the number of runs."""
    assign = htm.Assigner(level)
    counts = np.zeros(htm.leaf_count(level), dtype=np.int64)
    n_runs = 0
    # Threads suffice: NumPy lets them run at the same time. The chunks themselves are
    # read and cleaned one by one, here.
    pending = deque()
    with ThreadPoolExecutor(workers) as pool:
        for sources in chunks:
            names, units, data = sources.names, sources.units, sources.data
            del sources
            if workers == 1:
                _write_run(data, assign, counts, _run_paths(scratch, n_runs))
            else:
                # The pool also forgets a chunk once it is written, so at most
                # ``workers`` of them are in memory besides the one being read.
                if len(pending) == workers:
                    pending.popleft().result()
                paths = _run_paths(scratch, n_runs)
                pending.append(pool.submit(_write_run, data, assign, counts, paths))
            del data  # before the next chunk is read
            n_runs += 1
        for future in pending:
            future.result()
    return names, units, counts, n_runs


_count_lock = threading.Lock()


def _write_run(data, assign, counts, paths):
    leaves = assign(data[:, 0], data[:, _DEC]) - htm.first_node(assign.level)
    order = np.lexsort((data[:, _DEC], leaves))
    leaves = leaves[order].astype(np.int32)
    rows_path, leaves_path = paths
    np.save(rows_path, data[order])
    np.save(leaves_path, leaves)
    occupied, number = np.unique(leaves, return_counts=True)
    with _count_lock:
        counts[occupied] += number


def _split(counts, level, n_columns, workers):
    """Divide the leaves into at most ``workers`` ranges ``(first, stop)`` that take
    about as long to write. No data file is shared between two."""
    occupied = np.flatnonzero(counts)
    cost = np.cumsum(counts[occupied] * n_columns * 8 + _TRIXEL_COST)
    targets = cost[-1] * np.arange(1, workers) / workers
    nodes = occupied[np.searchsorted(cost, targets)] + htm.first_node(level)
    nodes -= nodes % files.TRIXELS_PER_FILE  # the first trixel of a file
    inner = np.clip(nodes - htm.first_node(level), 0, len(counts))
    edges = np.unique([0, *inner.tolist(), len(counts)]).tolist()
    return list(zip(edges[:-1], edges[1:], strict=True))


def _run_processes(jobs):
    """Run ``_write_part`` for each job, in a process of its own: the HDF5 library does
    one thing at a time per process. Not with ``multiprocessing``, which would oblige
    the caller's script to have an ``if __name__ == "__main__"``."""
    code = "import json, sys; from catsHTM import external; "
    code += "external._write_part(*json.loads(sys.argv[1]))"
    path = os.pathsep.join([str(Path(__file__).parent.parent), *filter(None, sys.path)])
    environment = {**os.environ, "PYTHONPATH": path}
    running = []
    try:
        for job in jobs:
            log = tempfile.TemporaryFile("w+")
            command = [sys.executable, "-P", "-c", code, json.dumps(job)]
            process = subprocess.Popen(
                command, env=environment, stdin=subprocess.DEVNULL, stdout=log, stderr=log
            )
            running.append((process, log))
        for process, log in running:
            if process.wait() != 0:
                log.seek(0)
                raise RuntimeError(f"writing the catalog failed:\n{log.read()[-2000:]}")
    finally:
        for process, log in running:
            process.kill()  # harmless if it has finished
            process.wait()
            log.close()


def _write_part(directory, name, scratch, n_runs, level, descendants, batch_rows, first, stop):
    """Write the trixels of the leaves ``first`` to ``stop``."""
    scratch = Path(scratch)
    runs = [
        tuple(np.load(path, mmap_mode="r") for path in _run_paths(scratch, i))
        for i in range(n_runs)
    ]
    counts = np.load(scratch / "counts.npy")
    counts[:first] = counts[stop:] = 0
    with files.TrixelWriter(directory, name) as writer:
        for batch in _batches(counts, batch_rows):
            _write_batch(writer, runs, *batch, counts, descendants, level)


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
