---
layout: base.liquid
title: Catalog data
lede: The code and the catalog data are separate. Here are the two ways to get the HDF5/HTM files a query needs.
---

The full catsHTM catalog set is large (~1.6 TB for everything), so you never need
all of it — only the index and the few trixel files covering the positions you
query.

If you use several folders or servers, list them once: see
[Catalog locations](/locations/).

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
the whole catalog. Built-in catalogs know their mirror location: every catalog on
[wao-data's list](https://wao-data.org/catsHTM/catsHTM_catalogs.html) is built in, and
the [README]({{ site.repo }}#what-are-the-available-catalogs) lists them all. For your
own, set `base_url` on the [`Catalog`](/add-a-catalog/) descriptor.

### Options

| Argument | Meaning |
| --- | --- |
| `fetch` | `True` to download missing files on demand (default `False`, local only) |
| `mirror_root` | base URL of the mirror (default: the wao-data mirror) |
| `verify_tls` | check TLS certificates when downloading (default `True`) |

### TLS certificates

Downloads check the server's TLS certificate, and stop with an error if it is not valid.
To use a mirror whose certificate cannot be checked but that you trust, pass
`verify_tls=False`.

### Catalogs you already have

If `catalogs_dir` already has the catalog, `fetch=True` only downloads the files that
are missing from it. First it checks that it is the same catalog as the mirror's, by
comparing their index files. If it isn't, for example because you built it yourself, you
get an error, and nothing is added to it.

It also checks that the files you downloaded earlier haven't changed on the mirror since:
see [Catalog locations](/locations/).

## Option B — pre-download a subset

If you prefer to stage files yourself (offline use, a shared volume, a cluster),
download the catalogs you need into `catalogs_dir` and call `cone_search` /
`xmatch_2cats` **without** `fetch` (the default). The on-disk layout is
`catalogs_dir/<catalog directory>/<cat>_htm*.hdf5`. See the project
[README]({{ site.repo }}#how-to-obtain-the-formatted-catalogs) for mirror
sources.

If a search needs a file that your copy doesn't have, you get an error naming the file.
(Up to version 0.4.1, `xmatch_2cats` took a missing file to mean that there are no sources
there, and missed matches.)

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
trixel files. If some files fail, it downloads the rest and then raises an error naming
them. It's **resumable** — already-downloaded files are skipped, so
re-running continues an interrupted download. Beware: full catalogs are large
(up to ~1 TB each). `mirror_root` and `verify_tls` work as for `cone_search`.
