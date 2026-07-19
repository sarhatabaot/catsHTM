---
layout: base.liquid
title: catsHTM-py
lede: Fast cone-search and cross-matching of large astronomical catalogs, stored as HDF5 partitioned into HTM trixels.
---

`catsHTM` stores a catalog as **HDF5 partitioned into HTM trixels** (a recursive
spherical-triangle mesh), plus an index describing the mesh tree. A cone search
descends the tree to the covering trixel(s), loads only those datasets, and
filters by great-circle distance — a few milliseconds per query, **independent of
catalog size**, because only the relevant trixels touch disk.

```python
import catsHTM

# sources within 500 arcsec of (RA, Dec) = (0, 0) radians in the FIRST catalog
cat, colcell, colunits = catsHTM.cone_search("FIRST", 0.0, 0.0, 500.0,
                                              catalogs_dir="./data")
```

## This is catsHTM-py

A modernized hard fork of [maayane/catsHTM]({{ site.upstream }}). The **import**
package is still `catsHTM`; the **distribution** is `catshtm-py`. Highlights:

- Python ≥ 3.12, `uv`-based tooling, a real test suite.
- A **pluggable catalog registry** — [adding a catalog](/add-a-catalog/) is data,
  not a code edit.
- The MATLAB `.mat` column map is now **optional**.

Algorithm and HDF5/HTM format by Eran O. Ofek; Python original by
Maayane T. Soumagnac. See the [paper](https://arxiv.org/abs/1805.02666).

## Start here

- [Install](/install/) — `uv add` / pip / from GitHub
- [The format](/format/) — how HDF5/HTM cone search works
- [Cone search](/cone-search/) and [Cross-match](/crossmatch/) — the core API
- [Add a catalog](/add-a-catalog/) — the registry
- [API reference](/api/)
