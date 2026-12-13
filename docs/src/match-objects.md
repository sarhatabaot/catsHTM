---
layout: base.liquid
title: Match objects
lede: Find the counterparts of a list of objects, such as transients, in one or more catalogs.
---

`match_objects` finds, for each of your objects, the catalog sources within a radius of
it. It does for all the objects at once what a loop of [cone searches](/cone-search/)
does, with the same results:

```python
import catsHTM

result = catsHTM.match_objects(
    ra, dec,                              # one entry per object
    ["GLADEplus", "GAIAEDR3", "WISE"],
    radius={"GLADEplus": 60, "GAIAEDR3": 2, "WISE": 3},   # arcsec, or one number for all
    coord_units="deg",                    # or "rad"
)

glade = result["GLADEplus"]
glade["object"]     # which of your objects: its index in ra and dec
glade["dist"]       # distance in arcsec
glade["n_within"]   # how many sources were within the radius
glade["pgc"]        # every column of the catalog
```

`coord_units` is required, so that degrees are never taken for radians.

## Returns

A dict with an array for each catalog. Each is a NumPy structured array with one row
for each object's nearest source. Objects with nothing within the radius have no row.
With `nearest=False`, there is a row for every source within the radius, sorted by
object and then by distance.

The fields are `object`, `dist` and `n_within`, then every column of the catalog, named
as `cone_search` names them. A name that repeats an earlier one gets `_2`, `_3`, ...
added. The units are in `array.dtype.metadata["units"]`.

To get a table:

```python
import pandas as pd
from astropy.table import Table

pd.DataFrame(glade)
Table(glade)
```

Catalogs hold only numbers. A name such as `J013747.78+231942.5` is made from the
position, and IDs such as PGC numbers are numeric columns.

## The same results as a cone search

For each object, the sources are exactly those that `cone_search` returns for the same
position and radius, and `dist` is computed the same way. If two sources are at the
same distance, the nearest is the one read first, which is the same every time.

## Speed

Each trixel that any object's circle touches is read, or downloaded, once. 50,000 objects
against a local copy of NVSS take about 2 seconds, against 48 seconds for a loop of cone
searches. For tens of objects, both are instant.

## Catalogs

Catalogs come from the [locations](/locations/) you set, or from `catalogs_dir`. `fetch`,
`mirror_root` and `verify_tls` work as in `cone_search`, and a catalog that lacks a file
gives the same error.

`sources_match`, which matches an array of positions against one catalog, is
deprecated. It searches a single circle around all the positions, which for objects
spread over the sky reads most of the catalog.
