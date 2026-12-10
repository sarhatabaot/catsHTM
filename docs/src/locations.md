---
layout: base.liquid
title: Catalog locations
lede: Use catalogs from several places, such as your own and wao-data's, without mixing them up.
---

List the places to look for catalogs once, in order of preference. A location is a
folder or a download server:

```python
import catsHTM

catsHTM.set_locations(["/data/my-catalogs", "https://wao-data.org/catsHTM"])

catsHTM.cone_search("NVSS", ra, dec, 10)      # yours, if you have it
catsHTM.cone_search("GAIADR2", ra, dec, 10)   # otherwise wao-data's
catsHTM.xmatch_2cats("NVSS", "GAIADR2")       # one from each
```

The list lasts until the end of the session, so call `set_locations` at the start of each
script. `set_locations([])` undoes it.

## Which copy is used

Each catalog comes from **the first location that has it**. To see which that is:

```python
>>> catsHTM.locate("NVSS")
CatalogLocation(name='NVSS', directory=PosixPath('/data/my-catalogs/NVSS'), url=None)
```

`url` is the server it is downloaded from, or `None` if it is in one of your folders.

Copies are never mixed, and a location is never skipped because of a problem with it:

- If your copy lacks a file that a search needs, you get an error. The file isn't taken
  from the next location.
- If a server doesn't answer, or a folder isn't there, you get an error. Otherwise your
  results could depend on whether a server was up.

## Downloads

Files from servers are downloaded as you need them; `fetch=True` is not needed. Each
server has its own folder, such as `~/.cache/catsHTM/wao-data.org/catsHTM`. Nothing is
downloaded into the folders you list.

Catalogs can be large. To keep downloads elsewhere:

```python
catsHTM.set_locations(
    ["/data/my-catalogs", "https://wao-data.org/catsHTM"],
    cache_dir="/data/catshtm-downloads",
)
```

## Using one folder

Passing `catalogs_dir` overrides the list for that call:

```python
catsHTM.cone_search("NVSS", ra, dec, 10, catalogs_dir="/data/other")
```
