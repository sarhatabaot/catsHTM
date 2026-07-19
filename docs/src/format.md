---
layout: base.liquid
title: The HDF5/HTM format
lede: How a catsHTM catalog is laid out on disk, and why cone search is fast regardless of catalog size.
---

A catalog is stored as **HDF5 partitioned into HTM trixels**. HTM (Hierarchical
Triangular Mesh) recursively tessellates the sphere into triangles; each triangle
("trixel") holds the sources that fall inside it. An **index** file describes the
mesh tree. A cone search descends the tree to the covering trixel(s), loads only
those datasets, and re-filters by great-circle distance.

Because only the relevant trixels are read, query time is roughly constant in
catalog size — a few milliseconds whether the catalog has 10⁶ or 10⁹ rows.

## Files per catalog

Each catalog is published as many small, independently-fetchable files:

| File | Contents |
|---|---|
| `<cat>_htm.hdf5` | the index — dataset `<cat>_HTM`, a `[13, n_mesh]` array |
| `<cat>_htm_%06d.hdf5` | trixel data — dataset `htm_%06d`, stored `[cols, sources]` |
| `<cat>_htmColCell.mat` | MATLAB column map (**optional** in catsHTM-py) |

## Index-array layout

The index dataset `<cat>_HTM` is a 2-D array indexed `[field, mesh]`:

| Rows | Meaning |
|---|---|
| 0 | mesh level |
| 1 | father-mesh index |
| 2–5 | child ("son") mesh indices — 1-based; **NaN at a leaf** |
| 6, 8, 10 | the mesh's three pole **longitudes** (radians) |
| 7, 9, 11 | the mesh's three pole **latitudes** (radians) |
| 12 | number of sources in the mesh (> 0 only at populated leaves) |

RA/Dec are stored in **radians** in the data rows.

## Trixel addressing

Two IDs are easy to conflate:

- A leaf mesh id maps to a dataset id `ds_id = leaf_id + 1` (datasets are
  1-based).
- The dataset name inside a file is `htm_%06d` using `ds_id`.
- The **file** holding it is `<cat>_htm_%06d.hdf5` with
  `file_id = floor(ds_id / ncat_in_file) * ncat_in_file` — i.e. `ncat_in_file`
  trixel datasets are grouped per file (100 by default).

In catsHTM-py the per-catalog `ncat_in_file` comes from the
[catalog registry](/add-a-catalog/), not a hardcoded constant.
