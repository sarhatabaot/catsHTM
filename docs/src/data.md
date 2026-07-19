---
layout: base.liquid
title: Catalog data
lede: The code and the catalog data are separate. Here are the two ways to get the HDF5/HTM files a query needs.
---

The full catsHTM catalog set is large (~1.6 TB for everything), so you never need
all of it — only the index and the few trixel files covering the positions you
query.

## Option A — on-demand fetch (recommended for a few positions)

Pass `fetch=True` to `cone_search`. It downloads just the catalog index and the
trixel file(s) covering your position into `catalogs_dir`, on first use, and
caches them there for next time.

```python
import catsHTM

cat, colcell, colunits = catsHTM.cone_search(
    "GLADEplus", ra_rad, dec_rad, 30,
    catalogs_dir="./data",   # cache location
    fetch=True,              # download what's needed on demand
)
```

A single cone search typically pulls a ~2 MB index plus one ~20 MB trixel — not
the whole catalog. Built-in catalogs (`GLADEplus`, `GAIAEDR3`, `WISE`, …) know
their mirror location; for your own, set `base_url` on the
[`Catalog`](/add-a-catalog/) descriptor.

### Options

| Argument | Meaning |
| --- | --- |
| `fetch` | `True` to download missing files on demand (default `False`, local only) |
| `mirror_root` | base URL of the mirror (default: the wao-data mirror) |
| `verify_tls` | verify TLS certificates when downloading (see the caveat below) |

### TLS caveat

The default `wao-data.org` mirror serves an **incomplete certificate chain**, so
certificate verification fails against it. `verify_tls` therefore defaults to
`False` (with a one-time warning). If you point `mirror_root` at a properly
provisioned mirror, pass `verify_tls=True` to enforce verification.

## Option B — pre-download a subset

If you prefer to stage files yourself (offline use, a shared volume, a cluster),
download the catalogs you need into `catalogs_dir` and call `cone_search` /
`xmatch_2cats` **without** `fetch` (the default). The on-disk layout is
`catalogs_dir/<catalog directory>/<cat>_htm*.hdf5`. See the project
[README]({{ site.repo }}#how-to-obtain-the-formatted-catalogs) for mirror
sources.

> `xmatch_2cats` also takes `fetch=True` — it downloads both catalogs' index,
> column map and the trixels it touches on demand. A large cross-match can pull
> many trixels, so pre-downloading (Option B) is often the better choice there.

To download a **whole catalog** at once (rather than fetching trixels as you go),
use `download_catalog`:

```python
import catsHTM

# fetch the index, column map, and every trixel file into ./data/GLADEplus/
n = catsHTM.download_catalog("GLADEplus", catalogs_dir="./data")
```

It resolves the catalog from the registry and pulls the index, `.mat`, and all
trixel files. It's **resumable** — already-downloaded files are skipped, so
re-running continues an interrupted download. Beware: full catalogs are large
(up to ~1 TB each). `mirror_root` and `verify_tls` work as for `cone_search`.
