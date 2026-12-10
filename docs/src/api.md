---
layout: base.liquid
title: API reference
lede: The public surface of catsHTM-py. Everything below is available on `import catsHTM`.
---

## Search

### `cone_search(CatName, RA, Dec, Radius, catalogs_dir="./data", ...)`

Sources inside a circle on the sky. `RA`/`Dec` in radians, `Radius` in arcsec.
Returns `(cat, colcell, colunits)`. `NcatinFile` and the column map are resolved
from the [registry](/add-a-catalog/) when not given. See
[Cone search](/cone-search/).

### `xmatch_2cats(Catname1, Catname2, Search_radius=2, catalogs_dir="./data", ...)`

For each source in catalog 1, find the nearest source in catalog 2 within
`Search_radius` arcsec. See [Cross-match](/crossmatch/).

### `sources_match(CatName, Cat, SearchRadius_arcs=2, catalog_dir="./data")`

Match an in-memory array of positions against a catalog.

### `search_htm_ind(...)` · `htm_search_cone(...)`

Lower-level HTM tree descent used by `cone_search` — return the leaf trixels that
intersect a cone.

## Downloading data

### `download_catalog(name, catalogs_dir="./data", *, mirror_root=None, verify_tls=False, attempts=6, progress=True)`

Download a whole catalog (index, column map, and every trixel file) into
`catalogs_dir`. Resumable — cached files are skipped. Returns the number of files
present. See [Catalog data](/data/).

## Creating catalogs

### `create_catalog(data, name, out_dir, *, ra="ra", dec="dec", coord_units=None, column_names=None, column_units=None, htm_level="auto", overwrite=False, max_memory_gb=2, workers=1)`

Build a catalog from an Astropy `Table`, a pandas `DataFrame` or a 2-D array, or
from an iterable of them if it does not fit in memory. The files go in
`out_dir/name/`. Returns that directory's `Path`. See [Create a catalog](/create-a-catalog/).

## Catalogs (registry)

The registry (`catsHTM.registry`) is where catalog layout and columns are
declared. See [Add a catalog](/add-a-catalog/).

| Name | Purpose |
|---|---|
| `Catalog(...)` | descriptor: `name`, `cat_dir`, `ncat_in_file`, `columns`, `base_url`, templates |
| `register(catalog, *, replace_existing=True)` | add a catalog |
| `get(name)` | descriptor for `name` (synthesizes a default for unknown names) |
| `catalog_dir(name)` | on-disk directory (replaces the old `get_CatDir`) |
| `ncat_in_file(name)` | trixels-per-file grouping |
| `columns(name)` | configured column map, or `None` |
| `is_registered(name)` · `all_catalogs()` | introspection |

### `get_CatDir(CatName)`

Backward-compatible shim returning a catalog's on-disk directory; now delegates to
`registry.catalog_dir`.

## Loading helpers

| Function | Purpose |
|---|---|
| `load_trix_by_ind(CatName, index, ...)` | load one trixel's rows by index |
| `load_colcell(CatDir, CatName)` | read a `.mat` column map |
| `read_ztf_HDF_matched(FieldID, Lines, ...)` | read matched ZTF light-curve rows |
| `clear_index_cache()` | empty the in-process HTM-index cache (free memory / force reload) |

## Version

```python
import catsHTM
catsHTM.__version__
```
