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
and 20 columns took 5 seconds at level 7 and 93 seconds at level 10. See
[Performance](/performance/) for measurements of a real survey.

## Memory

A single table is held in memory, plus up to two float64 copies of it, at 8 bytes
per value. A million rows of 20 columns is 160 MB, and peaked at about 500 MB.

### Tables larger than memory

Pass the table in pieces: a list of tables, or better, something that reads them one at a
time. All the other arguments stay the same.

```python
import pandas as pd

with pd.read_csv("huge.csv", chunksize=1_000_000) as chunks:
    catsHTM.create_catalog(chunks, "MYSURVEY", "./data", coord_units="deg")
```

For other sources, write a generator. This one reads a list of FITS files:

```python
def chunks():
    for path in paths:
        yield Table.read(path)

catsHTM.create_catalog(chunks(), "MYSURVEY", "./data")
```

- About a million rows per piece works well.
- Every piece must have the same columns. The first one decides which columns are kept.
- **Speed:** pass `workers=4` to use four CPU cores. Reading your data is not sped up, so
  it helps most when that is quick.
- **Memory:** one piece with its working copies, plus another for each worker, plus up to `max_memory_gb` (2 by
  default) while writing the catalog.
- **Disk:** while building, twice the size of the finished catalog. The temporary files
  are in a hidden folder next to the catalog, and are removed at the end. If the process
  is killed, delete that folder yourself.
- A build that fails has to start over.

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
