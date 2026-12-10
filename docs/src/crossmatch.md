---
layout: base.liquid
title: Cross-match
lede: For each source in one catalog, find the nearest source in another.
---

```python
import catsHTM

catsHTM.xmatch_2cats(
    "FIRST",              # catalog 1
    "TMASSxsc",           # catalog 2 (2MASS extended sources)
    catalogs_dir="./data",
    Search_radius=10,     # arcsec
    save_results=True,
)
```

`xmatch_2cats` walks the trixels of the first catalog and, for each of its
sources, searches the second catalog within `Search_radius` for the nearest
counterpart. Both catalogs must be present under `catalogs_dir`, or come from your
[catalog locations](/locations/), which can be a different one for each.

## Key arguments

| Argument | Meaning |
|---|---|
| `Catname1`, `Catname2` | the two catalog names |
| `Search_radius` | match radius, in arcsec (default 2) |
| `catalogs_dir` | directory holding the HDF5/HTM files (default: your [catalog locations](/locations/), or `./data`) |
| `save_results` | write the matched catalogs to disk |
| `QueryAllFun` | optional callback run on the matched rows (see below) |

## Running your own function on the matches

`xmatch_2cats` accepts a `QueryAllFun` callback so you can filter or transform the
cross-matched rows as they are produced — for example, keeping only objects that
satisfy a criterion in **both** catalogs. See the project
[README]({{ site.repo }}#getting-information-on-the-cross-matched-sources-and-counterparts-and-running-your-own-function-on-the-outputs-of-the-cross-matcher)
for a worked example.

## Catalog names

Both catalogs are resolved through the [registry](/add-a-catalog/), so the same
names you pass to `cone_search` work here, including any you have registered
yourself.
