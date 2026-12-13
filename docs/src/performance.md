---
layout: base.liquid
title: Performance
lede: How long it takes to build a catalog, how much memory it needs, and how the result is checked.
---

These are measurements of [`create_catalog`](/create-a-catalog/) on named machines.
They are a baseline to compare later versions with, not a promise for your machine.

## FIRST

The [FIRST radio survey](https://sundog.stsci.edu/first/catalogs/readme.html)
(14Dec17 release) has 946,432 sources. The catalog is built from the survey's own FITS
table, with the same 14 columns as the MATLAB-built copy on wao-data.

### Build time

| Run | HTM level | Build time | Peak memory |
|---|---|---|---|
| [2026-12-10]({{ site.repo }}/blob/master/benchmarks/first-2026-12-10.json), work machine | 7 | **4.4 s** (4.4–4.6) | 519 MB |
| same | 5 | **2.1 s** (2.0–2.2) | 519 MB |
| [2026-12-10, faster builder]({{ site.repo }}/blob/master/benchmarks/first-2026-12-10-fast.json) | 7 | **1.9 s** (1.9–1.9) | 468 MB |
| same | 5 | **0.8 s** (0.8–0.9) | 465 MB |

Level 7 is what wao-data uses, and makes a 116 MB catalog. Level 5 is the automatic
choice, and makes a 107 MB one. The build time is that of `create_catalog` alone; reading
the FITS table first took 1.2 s.

Times are the median of five builds, with the range in parentheses. Each build ran in a
new process. The table was
already in the disk cache.

### Accuracy

The level 7 catalog was compared with both the survey's table and the wao-data catalog.
Everything matched:

| Check | Result |
|---|---|
| Sources | all 946,432 paired one to one |
| Positions | differ by at most 0.0000000003″ |
| Other values | all 11,357,184 identical |
| Trixels | every source in the same one |
| Files | the same 153 files, holding the same 17,948 datasets |
| Cone searches | 1,200 of each catalog, all agreeing with a brute-force search of the table |

"The same" allows for rounding in the last digits of the positions and of each trixel's
Dec index. A cone search took 1.1 ms on average, with radii of 2″, 60″ and 0.5° and the
files already read into memory by the checks.

## NVSS

The [NVSS radio survey](https://heasarc.gsfc.nasa.gov/w3browse/all/nvss.html) has
1,773,484 sources over most of the sky. The catalog is built from HEASARC's copy of the
authors' table, with the same 12 columns as wao-data.

### Build time

| Run | HTM level | Build time | Peak memory |
|---|---|---|---|
| [2026-12-10]({{ site.repo }}/blob/master/benchmarks/nvss-2026-12-10.json), work machine | 7 | **9.7 s** (9.7–9.8) | 616 MB |
| same | 5 | **3.4 s** (3.3–3.4) | 616 MB |
| [2026-12-10, faster builder]({{ site.repo }}/blob/master/benchmarks/nvss-2026-12-10-fast.json) | 7 | **4.7 s** (4.7–4.7) | 626 MB |
| same | 5 | **1.6 s** (1.5–1.7) | 613 MB |

Level 7 makes a 196 MB catalog, and level 5 a 173 MB one. Reading the table first took
2.0 s.

### Accuracy

The catalog matches the survey's table: every source, every position and all 17,734,840
other values. It has the same files, trixels and index as wao-data, and 1,212 cone
searches agreed with a brute-force search of the table.

Some of **wao-data's own NVSS values are wrong**. Every difference between the two
catalogs is one of these:

| Column on wao-data | What is wrong | Sources |
|---|---|---|
| `Flux` | leading digits missing above 10,000 mJy: 118,369 became 18,369 | 61 |
| `errFlux` | leading digits missing above 1,000 mJy | 6 |
| `MajorAxis`, `MinorAxis` | leading digit missing above 100″: 108.7 became 8.7 | 22,756 and 3,546 |
| `PA` | decimals missing | 255,338 |
| `errPA` | holds a copy of `PA`, not its error | 283,930 |
| all | two sources on a trixel edge, J044937-000000 and J180000-232650, are listed twice | 2 |

## 100 million sources

A made-up survey of 100 million sources and 20 columns, built
[in pieces](/create-a-catalog/) of a million sources with the
process limited to 4 GB of memory. 45% of the sources are crowded into small parts of the
sky.

| Run | Workers | Build time |
|---|---|---|
| [2026-12-10]({{ site.repo }}/blob/master/benchmarks/large-2026-12-10.json), work machine | 1 | **8.1 minutes** |
| [2026-12-10, faster builder]({{ site.repo }}/blob/master/benchmarks/large-2026-12-10-fast-1-worker.json) | 1 | **3.8 minutes** |
| [same]({{ site.repo }}/blob/master/benchmarks/large-2026-12-10-fast-4-workers.json), limited to 4 CPUs | 4 | **1.4 minutes** |

Each is one build, at level 8, of a 16 GB catalog. The time includes about half a minute
to make up the data. Memory use reached the 4 GB limit, part of it files that the system
keeps in memory only while there is room. Each time, all 2 billion values were read back
and matched, every source was in the right trixel, and 1,500 cone searches found their
source.

## Matching objects

[`match_objects`](/match-objects/) against a loop of cone searches, for 50,000 FIRST
sources, each moved by about 4″, matched against wao-data's NVSS on the local disk:

| Run | Radius | `match_objects` | Cone searches | Objects with a match |
|---|---|---|---|---|
| [2026-12-13, small radii]({{ site.repo }}/blob/master/benchmarks/match-objects-2026-12-13-small-radii.json), work machine | 1″ | **1.9 s** | 38 s | 445 |
| same | 3″ | **1.8 s** | 40 s | 3,604 |
| [2026-12-13]({{ site.repo }}/blob/master/benchmarks/match-objects-2026-12-13.json), work machine | 10″ | **2.0 s** | 48 s | 19,757 |
| same | 60″ | **2.0 s** | 54 s | 31,531 |

`match_objects` times are the median of three runs. For every object, its matches were
the same as its cone search returned, and its nearest match the closest of those.

Most of the time goes to finding and reading the trixels, so it hardly depends on the
radius. Few objects match at 1″ because each was moved by about 4″ from its FIRST
source; the larger radii test the matching itself more, with more sources in each
circle.

## Machines

| | Work machine |
|---|---|
| CPU | Intel Core Ultra 7 155H, 22 threads |
| Memory | 47 GB |
| Disk | NVMe SSD |
| Limits | 2 CPUs, 6 GB of memory, low priority |
| Software | Python 3.13.11, NumPy 2.5.1, h5py 3.16.0, Astropy 8.0.3, pandas 3.1.2 |
| catsHTM-py | commits `8685588` (FIRST) and `79700c0` (NVSS), with the same builder; the other builds were just after `c650f45`; matching objects at `d83693d` |

The machine was also in use for other work. A build is mostly single-threaded and used
about 1.1 CPUs on average, so the 2-CPU limit probably made little difference.

## Measure it yourself

From a clone of the [repository]({{ site.repo }}):

```sh
uv run --frozen scripts/baseline.py first
uv run --frozen scripts/baseline.py nvss
uv run --frozen scripts/large_build.py    # needs 40 GB of disk
uv run --frozen scripts/match_benchmark.py
```

The first run downloads about 200 MB for each survey; after that, the first two take a
minute or two each. Every script reports an error if any check fails, and saves every measurement in
`data/<catalog>/baseline.json`. Use `--cpus` and `--runs` to change the CPU limit and the
number of builds.

`match_benchmark.py` saves its measurements in `data/match/benchmark.json`.

To record a run, copy that file to
[`benchmarks/`]({{ site.repo }}/tree/master/benchmarks) and add a row to the tables above.
