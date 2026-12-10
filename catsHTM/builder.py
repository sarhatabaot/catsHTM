"""Write catsHTM catalogs: the files that ``cone_search`` and AstroPack read.

``create_catalog`` is the public entry point. The ``write_*`` functions below it take
a clean float64 matrix with RA and Dec [rad] in the first two columns.

Two MATLAB conventions shape these files: matrices are transposed on disk (MATLAB
stores by column, NumPy by row), and node and row numbers count from 1.
"""

from __future__ import annotations

import os
import re
import shutil
import tempfile
from itertools import groupby
from pathlib import Path

import h5py
import numpy as np
from scipy.io import savemat

from . import catalog_input, htm, params, reader, registry

__all__ = ["create_catalog"]

TRIXELS_PER_FILE = int(params.NcatinFile)
INDEX_STEP = 30  # a "_Ind" entry every this many rows
_DEC = 1


def write_trixel(file: h5py.File, node: int, rows: np.ndarray) -> None:
    """Write one trixel's sources, ``[sources, columns]`` sorted by Dec, and its
    ``_Ind`` dataset: ``[row number, Dec]`` of every 30th row and the last."""
    n_rows, n_cols = rows.shape
    name = params.htmTemplate % node
    # The last row is appended even when it is already listed, as in MATLAB: the
    # reader's binary search needs at least two entries.
    sampled = np.append(np.arange(1, n_rows + 1, INDEX_STEP), n_rows)
    index = np.column_stack([sampled, rows[sampled - 1, _DEC]])
    file.create_dataset(f"{name}_Ind", data=index.T)
    dataset = file.create_dataset(name, data=rows.T)
    dataset.attrs["NCOL"] = float(n_cols)
    dataset.attrs["NROW"] = float(n_rows)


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
    for file_id, group in groupby(groups, key=lambda g: g[0] // TRIXELS_PER_FILE):
        filename = params.CatFileTemplate % (name, file_id * TRIXELS_PER_FILE)
        with h5py.File(directory / filename, "x") as file:
            for node, start, count in group:
                write_trixel(file, node, data[order[start : start + count]])

    leaf_counts = np.zeros(htm.leaf_count(level))
    leaf_counts[trixels - htm.first_node(level)] = counts
    write_index(directory, name, level, leaf_counts)
    write_colcell(directory, name, column_names, column_units)


def create_catalog(
    data,
    name,
    out_dir,
    *,
    ra="ra",
    dec="dec",
    coord_units=None,
    column_names=None,
    column_units=None,
    htm_level="auto",
    overwrite=False,
) -> Path:
    """Build a catsHTM catalog from a table, ready for ``cone_search``.

    The files are written to ``out_dir/name/``, so pass the same ``out_dir`` as
    ``catalogs_dir`` when searching. RA and Dec become the first two columns, in
    radians. The whole table is held in memory.

    data : Astropy ``Table``, pandas ``DataFrame`` or 2-D array.
    name : catalog name; letters, digits and hyphens only.
    out_dir : directory that holds your catalogs.
    ra, dec : coordinate columns, by name or position.
    coord_units : ``"deg"`` or ``"rad"``; needed unless the columns have units.
    column_names : names of an array's columns.
    column_units : a list, or a dict of name to unit; a Table's own units by default.
    htm_level : 1-11, or ``"auto"`` to choose it from the number of sources. Use a
        higher level than automatic for a dense catalog of a small area.
    overwrite : replace an existing catalog of this name.

    Returns the catalog's directory. If anything fails, an existing catalog is left
    as it was.
    """
    _check_name(name)
    if htm_level != "auto":
        htm.check_level(htm_level)
    out_dir = Path(out_dir)
    target = out_dir / name
    _check_target(target, name, overwrite)

    sources = catalog_input.clean(data, ra, dec, coord_units, column_names, column_units)
    level = htm.choose_level(len(sources.data)) if htm_level == "auto" else htm_level

    # Build beside the target, then rename: a half-written catalog is never visible.
    out_dir.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=f".{name}-", dir=out_dir))
    try:
        write_catalog(work / "new", name, sources.data, sources.names, sources.units, level)
        _swap_in(work / "new", target, work / "old")
    finally:
        # Keep the folder if it holds the only copy of the old catalog.
        if target.exists() or not (work / "old").exists():
            shutil.rmtree(work, ignore_errors=True)

    reader.clear_index_cache()
    registry.register(registry.Catalog(name=name))
    return target


def _check_name(name):
    if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9-]*", name):
        # an underscore would end the name early when the reader parses a filename
        raise ValueError(
            f"catalog name {name!r} may only have letters, digits and hyphens, "
            "and must not start with a hyphen"
        )
    if registry.is_registered(name) and registry.get(name) != registry.Catalog(name=name):
        raise ValueError(
            f"catalog name {name!r} is taken: it is registered with its own directory or columns"
        )


def _check_target(target, name, overwrite):
    if not (target.exists() or target.is_symlink()):
        return
    if not overwrite:
        raise FileExistsError(f"{target} already exists; pass overwrite=True to replace it")
    if target.is_symlink() or not target.is_dir():
        raise FileExistsError(f"{target} is not a plain directory; not replacing it")
    ours = re.compile(rf"{re.escape(name)}_htm(_\d{{6,}}\.hdf5|\.hdf5|ColCell\.mat)")
    foreign = sorted(p.name for p in target.iterdir() if not ours.fullmatch(p.name) or p.is_dir())
    if foreign:
        raise FileExistsError(
            f"{target} holds files that are not part of catalog {name!r} "
            f"({', '.join(foreign[:3])}); not replacing it"
        )


def _swap_in(new, target, old):
    """Move ``new`` to ``target``; what was there goes to ``old``, or back on failure."""
    replacing = target.exists()
    if replacing:
        os.rename(target, old)
    try:
        os.rename(new, target)
    except BaseException:
        if replacing:
            os.rename(old, target)
        raise
