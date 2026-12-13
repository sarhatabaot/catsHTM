"""Match a list of objects against catalogs: :func:`match_objects`.

For each catalog, the trixels that each object's circle touches are found for all the
objects at once, read (or downloaded) once each, and matched with a k-d tree. The
result for each object is exactly what ``cone_search`` returns for it: the same
trixels, and the same test of distance.
"""

from __future__ import annotations

import math
import os
import warnings

import h5py
import numpy as np
from scipy.spatial import cKDTree

from . import celestial, locations, reader, registry

__all__ = ["match_objects"]

# Rows of the index file: sons, poles of the three sides, and number of sources.
_SONS = slice(2, 6)
_POLES_LON = [6, 8, 10]
_POLES_LAT = [7, 9, 11]
_NSRC = 12
_RA, _DEC = 0, 1  # columns of the trixel files
_BATCH_SOURCES = 1_000_000  # read at most this many sources at a time, about 200 MB
_FIELDS = ("object", "dist", "n_within")


def match_objects(
    ra,
    dec,
    catalogs,
    radius,
    *,
    coord_units,
    nearest=True,
    catalogs_dir=None,
    fetch=False,
    mirror_root=None,
    verify_tls=True,
):
    """Find the sources of each catalog within ``radius`` of each object.

    ``ra`` and ``dec`` are the objects' positions, in ``coord_units``: ``"deg"`` or
    ``"rad"``. ``catalogs`` is a catalog name or a list of them. ``radius`` is in
    arcsec: one number, or a ``{catalog: radius}`` dict.

    Returns ``{catalog: array}``. Each array is a NumPy structured array with a row for
    each object's nearest source, or with ``nearest=False`` for every source within the
    radius. Objects without one have no row. Its fields:

    - ``object``: the object's index in ``ra`` and ``dec``;
    - ``dist``: the distance in arcsec;
    - ``n_within``: how many of the catalog's sources are within the radius;
    - then every column of the catalog, named as ``cone_search`` names them. A name
      that repeats an earlier one gets ``_2``, ``_3``, ... added. Their units are in
      ``array.dtype.metadata["units"]``.

    Rows are sorted by object, then by distance. Catalogs come from the locations set
    with :func:`set_locations`, or from ``catalogs_dir``; ``fetch``, ``mirror_root``
    and ``verify_tls`` work as in ``cone_search``.
    """
    ra, dec = _positions(ra, dec, coord_units)
    names = [catalogs] if isinstance(catalogs, str) else list(catalogs)
    radii = _radii(names, radius)
    download = {"fetch": fetch, "mirror_root": mirror_root, "verify_tls": verify_tls}
    return {
        name: _match_catalog(name, ra, dec, radii[name], nearest, catalogs_dir, download)
        for name in names
    }


def _positions(ra, dec, coord_units):
    if coord_units not in ("deg", "rad"):
        raise ValueError(f'catsHTM: coord_units must be "deg" or "rad", not {coord_units!r}')
    ra = np.atleast_1d(np.asarray(ra, dtype=np.float64))
    dec = np.atleast_1d(np.asarray(dec, dtype=np.float64))
    if ra.ndim != 1 or ra.shape != dec.shape:
        raise ValueError(
            f"catsHTM: ra and dec must be 1-D and as long, not {ra.shape} and {dec.shape}"
        )
    if not (np.isfinite(ra).all() and np.isfinite(dec).all()):
        raise ValueError("catsHTM: ra and dec must not be NaN or infinite")
    if coord_units == "deg":
        ra, dec = np.radians(ra), np.radians(dec)
    if (np.abs(dec) > math.pi / 2).any():
        raise ValueError(f"catsHTM: dec must be within +-90 deg; are the {coord_units!r} right?")
    return ra, dec


def _radii(names, radius):
    if isinstance(radius, dict):
        missing = [name for name in names if name not in radius]
        if missing:
            raise ValueError(f"catsHTM: no radius for {missing}")
        radii = {name: radius[name] for name in names}
    else:
        radii = dict.fromkeys(names, radius)
    for name, value in radii.items():
        if not (np.isscalar(value) and np.isfinite(value) and value > 0):
            raise ValueError(f"catsHTM: the radius for {name!r} must be a positive number")
    return radii


def _match_catalog(name, ra, dec, radius_arcsec, nearest, catalogs_dir, download):
    catalogs_dir, store = locations.resolve(name, catalogs_dir, **download)
    cat = registry.get(name)
    directory = os.path.join(catalogs_dir, cat.directory)
    index_file = cat.index_file_template % name
    if store is not None:
        store.ensure(index_file)
    index = reader._load_index(os.path.join(directory, index_file), name + "_HTM")
    # As in cone_search, to get the same radius to the last bit.
    radius = radius_arcsec / ((180.0 / math.pi) * 3600)

    obj, leaf = _cones(index, ra, dec, radius)
    keep = index[_NSRC, leaf] > 0  # trixels without sources need not have data
    obj, leaf = obj[keep], leaf[keep]

    matches, width = [], None
    for leaves in _batches(np.unique(leaf), index[_NSRC]):
        data, source_leaf = _read(name, cat, directory, store, leaves)
        width = data.shape[1]
        in_batch = np.isin(leaf, leaves)
        matches.append(_pairs(ra, dec, radius, obj[in_batch], leaf[in_batch], data, source_leaf))

    column_names, units = _columns(name, cat, directory, store, width)
    return _result(matches, column_names, units, nearest)


def _cones(index, ra, dec, radius):
    """Every (object, leaf) pair whose circle and trixel touch.

    ``reader.htm_search_cone`` for all the objects at once, with the same arithmetic,
    so it finds the same leaves.
    """
    n = len(ra)
    obj = np.repeat(np.arange(n), 8)
    node = np.tile(np.arange(8), n)
    found_obj, found_leaf = [np.empty(0, np.int64)], [np.empty(0, np.int64)]
    while len(node):
        lon, lat = index[_POLES_LON][:, node], index[_POLES_LAT][:, node]
        cos_dist = np.multiply(np.sin(lat), np.sin(dec[obj])) + np.multiply(
            np.cos(lat), np.cos(dec[obj])
        ) * np.cos(lon - ra[obj])
        dist = np.arccos(np.clip(cos_dist, -1.0, 1.0))
        touches = np.all(dist <= 0.5 * math.pi + radius, axis=0)
        obj, node = obj[touches], node[touches]
        sons = index[_SONS][:, node]
        is_leaf = np.isnan(sons).all(axis=0)
        found_obj.append(obj[is_leaf])
        found_leaf.append(node[is_leaf])
        obj = np.repeat(obj[~is_leaf], 4)
        node = (sons[:, ~is_leaf].T.ravel() - 1).astype(np.int64)
    return np.concatenate(found_obj), np.concatenate(found_leaf)


def _batches(leaves, counts):
    """``leaves`` in groups of at most ``_BATCH_SOURCES`` sources, or one leaf if larger."""
    start, total = 0, 0
    for i, leaf in enumerate(leaves):
        count = int(counts[leaf])
        if total and total + count > _BATCH_SOURCES:
            yield leaves[start:i]
            start, total = i, 0
        total += count
    if len(leaves):
        yield leaves[start:]


def _read(name, cat, directory, store, leaves):
    """The sources of ``leaves``, and the leaf of each; each file is opened once."""
    ids = leaves + 1  # trixel numbers in the files start at 1
    file_ids = (ids // cat.ncat_in_file) * cat.ncat_in_file
    blocks, block_leaf = [], []
    for file_id in np.unique(file_ids):
        filename = cat.cat_file_template % (name, file_id)
        if store is not None:
            store.ensure(filename)
        path = os.path.join(directory, filename)
        wanted = ids[file_ids == file_id]
        with h5py.File(path, "r") if os.path.isfile(path) else _missing() as file:
            for trixel in wanted:
                dataset = cat.htm_template % trixel
                if file is None or dataset not in file or file[dataset].size == 0:
                    reader._load_trixel(directory, filename, dataset)  # raises its error
                blocks.append(np.asarray(file[dataset], dtype=np.float64).T)
                block_leaf.append(np.full(len(blocks[-1]), trixel - 1))
    return np.concatenate(blocks), np.concatenate(block_leaf)


class _missing:
    """Stands in for a file that isn't there, so that reading it raises the usual error."""

    def __enter__(self):
        return None

    def __exit__(self, *exc):
        return False


def _pairs(ra, dec, radius, obj, leaf, data, source_leaf):
    """(object, row, distance) for each source within ``radius`` of an object, among
    the sources of the leaves that the object's circle touches."""
    objects = np.unique(obj)
    tree = cKDTree(_unit(data[:, _RA], data[:, _DEC]))
    # The chord of the radius, a little longer, so that rounding loses nothing: the
    # distance test below decides.
    chord = 2 * math.sin(min(radius, math.pi) / 2) * (1 + 1e-9) + 1e-15
    found = tree.query_ball_point(_unit(ra[objects], dec[objects]), chord)
    lengths = np.fromiter((len(f) for f in found), dtype=np.int64, count=len(found))
    pair_obj = np.repeat(objects, lengths)
    pair_row = np.fromiter((r for f in found for r in f), dtype=np.int64, count=lengths.sum())
    # Only sources in a leaf of the object's own circle, as cone_search reads them.
    n_leaves = int(max(leaf.max(initial=0), source_leaf.max(initial=0))) + 1
    allowed = np.unique(obj * n_leaves + leaf)
    keep = np.isin(pair_obj * n_leaves + source_leaf[pair_row], allowed)
    pair_obj, pair_row = pair_obj[keep], pair_row[keep]
    dist = celestial.sphere_distance_fast(
        ra[pair_obj], dec[pair_obj], data[pair_row, _RA], data[pair_row, _DEC]
    )
    within = dist < radius  # as cone_search
    return pair_obj[within], dist[within], data[pair_row[within]]


def _unit(ra, dec):
    cos_dec = np.cos(dec)
    return np.column_stack([np.cos(ra) * cos_dec, np.sin(ra) * cos_dec, np.sin(dec)])


def _columns(name, cat, directory, store, width):
    """Column names and units, as cone_search gives them."""
    columns = cat.columns
    mat = None
    if columns is None:
        colcell = cat.colcell_template % name
        if store is not None:
            store.ensure(colcell, required=False)
        path = os.path.join(directory, colcell)
        if os.path.isfile(path):
            mat = reader._read_colcell(path)
        else:
            warnings.warn(
                f"catsHTM: no column map for {name!r} (descriptor has no columns and {colcell} is "
                "absent); returning generic column names.",
                stacklevel=4,
            )
    if width is None:  # nothing was read: as many columns as are known
        if mat is not None:
            width = max(np.shape(mat["ColCell"]))
        elif columns is not None:
            width = max(columns.values()) + 1
        else:
            width = 0
    names, units = reader._build_colcell(width, columns, mat)
    names = [f"col{i}" if n is None else str(n) for i, n in enumerate(names)]
    units = [" " if u is None else str(u) for u in units]
    return names, units


def _unique(names):
    seen, out = set(_FIELDS), []
    for name in names:
        new, k = name, 1
        while new in seen:
            k += 1
            new = f"{name}_{k}"
        seen.add(new)
        out.append(new)
    return out


def _result(matches, column_names, units, nearest):
    if matches:
        obj = np.concatenate([m[0] for m in matches])
        dist = np.concatenate([m[1] for m in matches])
        rows = np.concatenate([m[2] for m in matches])
    else:
        obj, dist = np.empty(0, np.int64), np.empty(0)
        rows = np.empty((0, len(column_names)))
    n_within = np.bincount(obj, minlength=obj.max(initial=-1) + 1)[obj]
    # By object, then distance, then the order in which they were read.
    order = np.lexsort((np.arange(len(obj)), dist, obj))
    if nearest:
        first = np.ones(len(order), dtype=bool)
        first[1:] = obj[order][1:] != obj[order][:-1]
        order = order[first]

    fields = _unique(column_names[: rows.shape[1]])
    dtype = np.dtype(
        [("object", np.int64), ("dist", np.float64), ("n_within", np.int64)]
        + [(field, np.float64) for field in fields],
        metadata={"units": dict(zip(fields, units, strict=False))},
    )
    result = np.empty(len(order), dtype=dtype)
    result["object"] = obj[order]
    result["dist"] = dist[order] * (180.0 / math.pi) * 3600
    result["n_within"] = n_within[order]
    for i, field in enumerate(fields):
        result[field] = rows[order, i]
    return result
