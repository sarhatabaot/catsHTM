---
layout: base.liquid
title: Create a catalog
lede: Turn your own table of sources into a catsHTM catalog, ready for cone searches and cross-matching.
---

`create_catalog` takes an Astropy `Table`, a pandas `DataFrame` or a 2-D NumPy
array and writes the [catalog files](/format/):

```python
import catsHTM
from astropy.table import Table

table = Table.read("mysurvey.fits")
catsHTM.create_catalog(table, "MYSURVEY", "./data")

cat, names, units = catsHTM.cone_search("MYSURVEY", ra_rad, dec_rad, 10,
                                        catalogs_dir="./data")
```

The files go in `./data/MYSURVEY/`. The name may contain letters, digits and
hyphens, but no underscores.

## Coordinates

The coordinate columns are called `ra` and `dec` unless you say otherwise, and
upper or lower case does not matter. They must be in degrees or radians. A
DataFrame or array has no units, so state them:

```python
catsHTM.create_catalog(df, "MYSURVEY", "./data",
                       ra="RAJ2000", dec="DEJ2000", coord_units="deg")
```

An array needs column names too:

```python
catsHTM.create_catalog(array, "MYSURVEY", "./data", coord_units="deg",
                       column_names=["ra", "dec", "mag"],
                       column_units={"mag": "mag"})
```

In the catalog, RA and Dec are always the first two columns, in radians. Rows with
a missing RA or Dec are an error.

## The other columns

catsHTM files hold only float64 numbers, so:

- text, dates and columns with several values per row are **dropped**, with a warning;
- missing values become NaN;
- integers above 2<sup>53</sup>, such as Gaia source IDs, are **rounded**, with a
  warning. To keep one exactly, split it into two columns first, for example
  `id // 10**9` and `id % 10**9`.

## Choosing a level

A catalog divides the sky into triangles called trixels; each extra level splits every
trixel in four. The automatic level is the lowest from 4 to 10 that puts fewer
than 1000 sources in a trixel, averaged over the **whole sky**.

If your sources cover only part of the sky, that average is too low. Each search then
reads more rows than it needs. Pass a higher `htm_level` (up to 11):

```python
catsHTM.create_catalog(table, "MYSURVEY", "./data", htm_level=8)
```

Higher levels take longer to build. A test with a million sources across the sky
and 20 columns took 9 seconds at level 7 and 162 seconds at level 10. See
[Performance](/performance/) for measurements of a real survey.

## Memory

The whole table is held in memory, plus up to two float64 copies of it, at 8 bytes
per value. A million rows of 20 columns is 160 MB, and peaked at about 500 MB.

## Replacing a catalog

An existing catalog is only replaced if you pass `overwrite=True`. The new one is
built alongside it and swapped in at the end, so if the build fails the old one is
still there. A folder that contains any other files is never replaced.

## Using it later

The new catalog is [registered](/add-a-catalog/) for the rest of the session. In a
new session it still works, but the first search warns that the name is unknown.
To avoid that, register it:

```python
from catsHTM.registry import Catalog, register

register(Catalog(name="MYSURVEY"))
```
