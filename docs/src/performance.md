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

## Machines

| | Work machine |
|---|---|
| CPU | Intel Core Ultra 7 155H, 22 threads |
| Memory | 47 GB |
| Disk | NVMe SSD |
| Limits | 2 CPUs, 6 GB of memory, low priority |
| Software | Python 3.13.11, NumPy 2.5.1, h5py 3.16.0, Astropy 8.0.3 |
| catsHTM-py | commit `8685588` |

The machine was also in use for other work. A build is mostly single-threaded and used
about 1.1 CPUs on average, so the 2-CPU limit probably made little difference.

## Measure it yourself

From a clone of the [repository]({{ site.repo }}):

```sh
uv run --frozen scripts/first_baseline.py
```

The first run downloads about 200 MB; after that it takes about a minute. It reports an
error if any check fails, and saves every measurement in `data/first/baseline.json`.
Use `--cpus` and `--runs` to change the CPU limit and the number of builds.

To record a run, copy that file to
[`benchmarks/`]({{ site.repo }}/tree/master/benchmarks) and add a row to the table above.
