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

### When a catalog changes on the server

Every downloaded file is logged with its checksum, in `.catshtm-downloads.jsonl` beside
it. The first time a session downloads more of a catalog, catsHTM checks whether the
files you already have are still the server's. If not, you get an error instead of a mix
of old and new files. To get the new version, delete the old one:

```python
catsHTM.clear_downloads("GAIADR2")
```

This deletes only files that catsHTM downloaded, not your own catalogs. Searches that
need no download don't check, so they work offline on the version you have.

The check uses the lists of checksums that wao-data publishes. For a server without such
lists, only a change to the catalog's index file is noticed. Files downloaded by catsHTM
0.4.1 or earlier are not logged: for those, too, only a change to the index file is
noticed, and `clear_downloads` doesn't delete them.

## Using one folder

Passing `catalogs_dir` overrides the list for that call:

```python
catsHTM.cone_search("NVSS", ra, dec, 10, catalogs_dir="/data/other")
```
