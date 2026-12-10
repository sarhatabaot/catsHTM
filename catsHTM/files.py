"""Write the files of a catalog. They take clean float64 rows, with RA and Dec [rad] in
the first two columns.

Two MATLAB conventions shape these files: matrices are transposed on disk (MATLAB
stores by column, NumPy by row), and node and row numbers count from 1.
"""

from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np
from h5py import h5a, h5d, h5p, h5s, h5t
from scipy.io import savemat

from . import htm, params

TRIXELS_PER_FILE = int(params.NcatinFile)
INDEX_STEP = 30  # a "_Ind" entry every this many rows
_DEC = 1

_SCALAR = h5s.create(h5s.SCALAR)
_NO_TIMES = h5p.create(h5p.DATASET_CREATE)
_NO_TIMES.set_obj_track_times(False)  # as h5py does, so that files are reproducible


def write_trixel(file: h5py.File, node: int, rows: np.ndarray) -> None:
    """Write one trixel's sources, ``[sources, columns]`` sorted by Dec, and its
    ``_Ind`` dataset: ``[row number, Dec]`` of every 30th row and the last."""
    n_rows, n_cols = rows.shape
    name = params.htmTemplate % node
    # The last row is appended even when it is already listed, as in MATLAB: the
    # reader's binary search needs at least two entries.
    sampled = np.append(np.arange(1, n_rows + 1, INDEX_STEP), n_rows)
    index = np.column_stack([sampled, rows[sampled - 1, _DEC]])
    _create_dataset(file, f"{name}_Ind", index.T)
    dataset = _create_dataset(file, name, rows.T)
    for key, value in ((b"NCOL", n_cols), (b"NROW", n_rows)):
        attribute = h5a.create(dataset, key, h5t.IEEE_F64LE, _SCALAR)
        attribute.write(np.array(value, dtype=np.float64))


def _create_dataset(file, name, values):
    """``file.create_dataset``, without the overhead: it is called twice per trixel."""
    values = np.ascontiguousarray(values, dtype="<f8")
    space = h5s.create_simple(values.shape)
    dataset = h5d.create(file.id, name.encode(), h5t.IEEE_F64LE, space, _NO_TIMES)
    dataset.write(h5s.ALL, h5s.ALL, values)
    return dataset


class TrixelWriter:
    """Writes trixels, in increasing order, to the data files they belong in."""

    def __init__(self, directory, name):
        self._directory, self._name = Path(directory), name
        self._file, self._file_id = None, None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        if self._file is not None:
            self._file.close()

    def write(self, node: int, rows: np.ndarray) -> None:
        file_id = node - node % TRIXELS_PER_FILE
        if file_id != self._file_id:
            if self._file is not None:
                self._file.close()
            path = self._directory / (params.CatFileTemplate % (self._name, file_id))
            self._file, self._file_id = h5py.File(path, "x"), file_id
        write_trixel(self._file, node, rows)


def write_index(directory: Path, name: str, level: int, leaf_counts) -> None:
    """Write ``<name>_htm.hdf5``, the tree the reader descends."""
    table = htm.build_index(level, leaf_counts)
    with h5py.File(Path(directory) / (params.IndexFileTemplate % name), "x") as file:
        dataset = file.create_dataset(f"{name}_HTM", data=table.T)
        for i, column in enumerate(htm.INDEX_COLUMNS, start=1):
            dataset.attrs[f"Table.Col.{i}"] = np.bytes_(column)
        file.create_dataset("ColNames", shape=(0, 0), dtype="f8")  # AstroPack writes it empty


def write_colcell(directory: Path, name: str, column_names, column_units) -> None:
    """Write ``<name>_htmColCell.mat``: column names and units as 1xN cell arrays."""
    if len(column_names) != len(column_units):
        raise ValueError(f"{len(column_names)} column names but {len(column_units)} units")
    cells = {}
    for key, values in (("ColCell", column_names), ("ColUnits", column_units)):
        cells[key] = np.empty((1, len(values)), dtype=object)
        cells[key][0, :] = [str(value) for value in values]
    with (Path(directory) / (params.ColCelFile % name)).open("xb") as file:
        savemat(file, cells)


def write_catalog(directory, name, data, column_names, column_units, level) -> None:
    """Write a whole catalog into ``directory``, which is created if needed.

    ``data`` is ``[sources, columns]`` with RA and Dec [rad] first. Existing files are
    never overwritten; a failed write may leave a partial catalog behind.
    """
    htm.check_level(level)
    data = np.asarray(data, dtype=np.float64)
    if data.ndim != 2 or data.shape[0] < 1 or data.shape[1] < 2:
        raise ValueError(f"data must be [sources, columns] with RA and Dec, got {data.shape}")
    if not len(column_names) == len(column_units) == data.shape[1]:
        raise ValueError(
            f"{data.shape[1]} data columns, {len(column_names)} names, {len(column_units)} units"
        )
    nodes = htm.assign(data[:, 0], data[:, 1], level)
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)

    # Sort row numbers, not the data: by trixel, then Dec. lexsort is stable, so rows
    # of equal Dec keep their order.
    order = np.lexsort((data[:, _DEC], nodes))
    trixels, starts, counts = np.unique(nodes[order], return_index=True, return_counts=True)
    groups = zip(trixels.tolist(), starts.tolist(), counts.tolist(), strict=True)
    with TrixelWriter(directory, name) as writer:
        for node, start, count in groups:
            writer.write(node, data[order[start : start + count]])

    leaf_counts = np.zeros(htm.leaf_count(level))
    leaf_counts[trixels - htm.first_node(level)] = counts
    write_index(directory, name, level, leaf_counts)
    write_colcell(directory, name, column_names, column_units)
