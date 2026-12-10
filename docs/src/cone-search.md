---
layout: base.liquid
title: Cone search
lede: Find the catalog sources inside a circle on the sky.
---

```python
import catsHTM

cat, colcell, colunits = catsHTM.cone_search(
    "FIRST",          # catalog name
    0.0,              # RA  (radians)
    0.0,              # Dec (radians)
    500.0,            # search radius (arcsec)
    catalogs_dir="./data",
)
```

`cone_search` descends the HTM tree to the trixels covering the position, loads
only those, and returns the rows genuinely inside the cone.

## Returns

A 3-tuple:

- **`cat`** — a NumPy array, one row per source inside the cone, columns as stored
  in the catalog (RA/Dec in radians). Empty array if nothing matches.
- **`colcell`** — column names. From the catalog's [registry](/add-a-catalog/)
  column map if it has one, else the `.mat`, else generic `col0…colN`.
- **`colunits`** — column units (when known).

## Key arguments

| Argument | Meaning |
| --- | --- |
| `CatName` | catalog name (see [Add a catalog](/add-a-catalog/) for the registry) |
| `RA`, `Dec` | cone centre, in **radians** |
| `Radius` | search radius, in **arcsec** |
| `catalogs_dir` | directory holding (or caching) the HDF5/HTM files (default: your [catalog locations](/locations/), or `./data`) |
| `NcatinFile` | trixels-per-file grouping; resolved from the registry when omitted |
| `fetch` | download the index + covering trixels on demand (default `False`) — see [Catalog data](/data/) |

## Converting degrees to radians

`cone_search` takes radians. Convert as needed:

```python
import math
ra_rad, dec_rad = math.radians(261.2758), math.radians(28.8654)
cat, _, _ = catsHTM.cone_search("GLADEplus", ra_rad, dec_rad, 30.0,
                                catalogs_dir="./data")
```

`GLADEplus` is a built-in registry catalog, so its column map is known and no
`.mat` file is required.
