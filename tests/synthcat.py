"""Build tiny synthetic catsHTM catalogs on disk — no downloads.

A catsHTM catalog on disk is three kinds of file under ``<catalogs_dir>/<CatDir>/``:

* ``<cat>_htm.hdf5``        — index, dataset ``<cat>_HTM``, a ``[13, n_mesh]`` array
* ``<cat>_htm_%06d.hdf5``   — trixel data, dataset ``htm_%06d`` (id is 1-based),
                              stored ``[n_cols, n_sources]``
* ``<cat>_htmColCell.mat``  — MATLAB column map (``ColCell`` / ``ColUnits``)

This helper writes the smallest catalog that ``catsHTM.cone_search`` will read: a
single HTM level (the 8 root trixels), all leaves, with one source placed at
(``RA_DEG``, ``DEC_DEG``) in root-0. Modelled on the marshal ``_write_catshtm``
fixture (ADR 0005) but also emits the ``.mat`` that the upstream reader requires.
"""

from __future__ import annotations

import math
from pathlib import Path

import h5py
import numpy as np
from scipy.io import savemat

# Where the single synthetic source lives, and how wide a row is.
RA_DEG = 150.0
DEC_DEG = 22.0
N_COLS = 35


def write_catshtm(
    catalogs_dir: Path,
    cat: str,
    values: dict[int, float] | None = None,
    *,
    n_cols: int = N_COLS,
    ra_deg: float = RA_DEG,
    dec_deg: float = DEC_DEG,
    col_names: list[str] | None = None,
    write_mat: bool = True,
) -> Path:
    """Write a one-source synthetic catalog ``cat`` under ``catalogs_dir``.

    ``values`` maps column index -> value for the single source's row (column 0 is
    RA, column 1 is Dec, both in radians, and are set for you). Returns the
    catalog directory. The catalog name doubles as its directory (matches
    ``get_CatDir`` pass-through for non-whitelisted names). Set ``write_mat=False``
    to omit the ``.mat`` column map — useful for exercising a registry catalog
    whose columns come from its descriptor instead.
    """
    values = values or {}
    cat_dir = catalogs_dir / cat
    cat_dir.mkdir(parents=True, exist_ok=True)
    ra, dec = math.radians(ra_deg), math.radians(dec_deg)

    # Index: 8 root trixels, all leaves (NaN sons); root-0 holds the source.
    index = np.zeros((13, 8))
    index[2:6, :] = np.nan  # rows 2..5 = son ids; NaN => leaf
    index[[6, 8, 10], :] = ra  # three pole longitudes
    index[[7, 9, 11], :] = dec  # three pole latitudes
    index[12, 0] = 1  # row 12 = source count; only root-0
    with h5py.File(cat_dir / f"{cat}_htm.hdf5", "w") as f:
        f.create_dataset(f"{cat}_HTM", data=index)

    # Trixel data for leaf id 0 -> dataset htm_000001 in file _000000, stored
    # [cols, sources] (the reader transposes on load).
    row = np.zeros((n_cols, 1))
    row[0, 0], row[1, 0] = ra, dec
    for i, v in values.items():
        row[i, 0] = v
    with h5py.File(cat_dir / f"{cat}_htm_000000.hdf5", "w") as f:
        f.create_dataset("htm_000001", data=row)

    # Column map as a (1, n_cols) MATLAB cell array, matching the upstream reader.
    if write_mat:
        names = col_names or (["RA", "Dec"] + [f"col{i}" for i in range(2, n_cols)])
        colcell = np.empty((1, n_cols), dtype=object)
        colunits = np.empty((1, n_cols), dtype=object)
        for i in range(n_cols):
            colcell[0, i] = names[i]
            colunits[0, i] = "rad" if i < 2 else ""
        savemat(str(cat_dir / f"{cat}_htmColCell.mat"), {"ColCell": colcell, "ColUnits": colunits})

    return cat_dir
