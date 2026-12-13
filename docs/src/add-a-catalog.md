---
layout: base.liquid
title: Add a catalog
lede: In catsHTM-py, making a catalog known is data, not a code edit — and it does not require the MATLAB .mat column file.
---

Catalogs live in a **registry** (`catsHTM.registry`). The built-in catalog names
are seeded there; you add your own the same way. There are three routes:

1. **built-in** — shipped with the package;
2. **in-process** — call `register()` with a `Catalog`;
3. **plugin** — ship a package that advertises catalogs via an entry point.

To build catalog files from your own table, see
[Create a catalog](/create-a-catalog/).

## Register a catalog in your own code

```python
import catsHTM
from catsHTM.registry import Catalog, register

register(Catalog(
    name="MYSURVEY",            # the name you pass to cone_search / xmatch
    cat_dir="MYSURVEY",         # on-disk subdirectory (defaults to `name`)
    ncat_in_file=100,           # trixels grouped per HDF5 file
    columns={"ra": 0, "dec": 1, "mag": 5},  # optional: names the columns, no .mat needed
))

cat, colcell, colunits = catsHTM.cone_search("MYSURVEY", ra_rad, dec_rad, 10,
                                             catalogs_dir="./data")
# colcell -> ['ra', 'dec', 'col2', 'col3', 'col4', 'mag', ...]
```

When a catalog provides a `columns` map, `cone_search` uses it directly and
**skips the `.mat`**. If neither a `columns` map nor a `.mat` is present, generic
names (`col0`, `col1`, …) are returned. The built-in `GLADEplus`, `GAIAEDR3` and
`WISE` already ship with column maps.

## The `Catalog` descriptor

| Field | Default | Meaning |
|---|---|---|
| `name` | — | catalog name used everywhere (required) |
| `cat_dir` | `name` | on-disk subdirectory under `catalogs_dir` |
| `ncat_in_file` | `100` | trixel datasets grouped per HDF5 file |
| `columns` | `None` | `{name: column_index}` map; bypasses the `.mat` |
| `base_url` | `cat_dir` | where the catalog is on the download server, if not in `cat_dir` |
| `index_file_template` | `%s_htm.hdf5` | index filename template |
| `cat_file_template` | `%s_htm_%06d.hdf5` | trixel filename template |
| `htm_template` | `htm_%06d` | trixel dataset-name template |
| `colcell_template` | `%s_htmColCell.mat` | column-map filename template |

An **unknown** name still resolves — to a descriptor whose directory equals the
name, with a one-time warning — so nothing raises the way the old hardcoded
whitelist did.

## Ship catalogs as a plugin

A third-party package can register catalogs automatically on `import catsHTM` by
advertising an [entry point](https://packaging.python.org/en/latest/specifications/entry-points/)
in the group `catshtm.catalogs`, pointing at a callable that returns one or more
`Catalog` objects:

```toml
# in the plugin package's pyproject.toml
[project.entry-points."catshtm.catalogs"]
mysurvey = "mysurvey_catshtm:catalogs"
```

```python
# mysurvey_catshtm/__init__.py
from catsHTM.registry import Catalog

def catalogs():
    return [Catalog(name="MYSURVEY", columns={"ra": 0, "dec": 1, "mag": 5})]
```

A broken plugin emits a warning rather than breaking `import catsHTM`.

## Use another copy of a built-in catalog

Registering a catalog under a built-in name replaces the built-in one. For example,
`NEDz` is the copy of 2026-05-12 since version 0.6.0. The copy of 2018-05-02, which has
other columns (RA, Dec, ObjType, Velocity, z, RedshiftType, Mag, Filter), is still on
wao-data. To keep using it:

```python
from catsHTM.registry import Catalog, register

register(Catalog(name="NEDz", cat_dir="NED/20180502"))
```

## Inspecting the registry

```python
from catsHTM import registry

registry.is_registered("GLADEplus")   # True
registry.catalog_dir("TMASS")         # '2MASS'  (a legacy alias, now data)
registry.columns("WISE")              # {'ra': 0, 'dec': 1, 'w1': 4, 'w2': 8, 'w3': 12}
registry.all_catalogs()               # {name: Catalog, ...}
```
