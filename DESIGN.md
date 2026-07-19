# catsHTM-py rework — design doc

> **Status:** DRAFT / unapproved. This is the plan and justification for the
> rework, not a mandate to code. Nothing here is implemented until the owner
> signs off. Working agreement: *plan reviewed before changes; changes reviewed
> before commit.*
>
> **History:** supersedes the earlier `catshtm-handoff.md` (a briefing on the
> marshal "hack"), whose code-grounded technical content is folded into §5–§7.
> The self-hosted 11ty docs live under `docs/`; this file (`DESIGN.md`) is the
> rework's plan and justification.

The earlier handoff was written from inside the **marshal-app** project, where we
vendored a *read-path only*. This repo is the other side of that story: the
**full upstream `catsHTM` package** (`sarhatabaot/catsHTM`, a fork of
`maayane/catsHTM`), which we are hard-forking as **`catsHTM-py`**. The goal is to
**modernize and harden the package itself**, using the marshal hack as a
reference for what a clean, config-driven, testable reader looks like.

> **Naming.** Distribution name **`catsHTM-py`** (PyPI normalizes to
> `catshtm-py`, i.e. `pip install catshtm-py` / `uv add catshtm-py`); the *import*
> package stays `catsHTM` so `import catsHTM` is unchanged. "-py" makes clear this
> is the Python line of the Matlab-origin format.

---

## 1. What catsHTM is

catsHTM (Eran Ofek / AstroPack; Python port by Maayane Soumagnac) is the native
large-catalog format of the LAST/ULTRASAT ecosystem. A catalog is stored as
**HDF5 partitioned into HTM trixels** (Hierarchical Triangular Mesh — a recursive
spherical-triangle tessellation), plus an index file describing the mesh tree. A
cone search descends the tree to the covering trixel(s), loads only those
datasets, and filters by great-circle distance — **~2–4 ms per query,
independent of catalog size**, because only the relevant trixel(s) touch disk.

Each catalog is published as **~330 small, independently-fetchable files**:
`<cat>_htm_%06d.hdf5` trixel files + one `<cat>_htm.hdf5` index + a
`<cat>_htmColCell.mat` column map. The full published set is ~1.6 TB — so
"download everything" is never the local story; lazy per-trixel fetch is.

Reference: [Soumagnac & Ofek 2018](https://arxiv.org/abs/1805.02666).

## 2. Where things stand

### 2a. The upstream package (this repo) — what we're improving

- **Monolith.** `catsHTM/script.py` is **1,393 lines** exporting everything via
  `from .script import *`. Cone search, xmatch, HTM descent, HDF5 I/O, and
  MATLAB `.mat` column parsing all live together.
- **Hardcoded catalog whitelist.** Adding a catalog means hand-editing a giant
  `if/elif` chain in `get_CatDir(CatName)` (`script.py:32`) *and* the literal
  name list that `raise`s on anything unknown (`script.py:75`). **GLADE+ is not
  in the list** — this is exactly why marshal couldn't use upstream and vendored
  a reader instead.
- **Magic globals.** `params.py` hardcodes `NcatinFile=100.` (trixels-per-file)
  and the file templates as module globals. A catalog published with a different
  grouping would silently mis-address.
- **Version drift.** `__init__.py` says `0.2.2`; `setup.py` says `0.2.4`.
- **py2.7-era.** `setup.py` targets `python_requires='>=2.7.10'`, classifiers
  list 2.7 / 3.5. Deps: `h5py, scipy, tqdm, hdf5storage`.
- Public API worth preserving: `cone_search(...)`, `xmatch_2cats(...)`,
  `sources_match(...)`, `Number_of_trixels(...)`.

### 2b. The marshal "hack" — our reference for "good"

The vendored trio (stashed for reference; originals in
`Marshal-1/marshal-app/marshal_app/ingest/catalogs/`) is ~348 lines, pure
`numpy` + `h5py`, and demonstrates the patterns this rework should generalize:

- **`catshtm.py`** — the reader. HTM tree descent (`_htm_search_cone`), leaf
  selection (`_search_htm_ind`), spherical-polygon test (`_cone_in_polysphere`),
  and a public `cone_search(...)` that re-filters trixel overshoot by
  `_great_circle < radius`.
- **`catshtm_store.py`** — `TrixelStore`: lazy fetch of index + per-trixel files
  from the mirror on first need, cached in a volume. Atomic download (per-PID
  `.tmp` → `replace`, concurrency-safe), retry with capped exponential backoff.
- **`conematch.py`** — the port: `catshtm_nearest(cfg, ...)` as a generic
  backend; a swappable `nearest()` contract so local-files today / remote-service
  later needs no caller change.

**What the hack proved worth adopting upstream:**
1. **Columns are config, not parsed `.mat`.** The reader never opens the
   `.mat`; the caller passes the column layout. This is what makes it
   catalog-agnostic without a MATLAB dependency.
2. **Lazy remote store** beats "download 1.6 TB first" for most consumers.
3. **A clean port boundary** (`nearest()` / `cone_search()` contract) makes the
   backend swappable.
4. **Synthetic-HDF5 fixtures** test the whole descent with no download.

## 3. Goals & non-goals

**Decisions locked with the owner (2026-07-16):**
- **Distribution:** hard fork published as **`catsHTM-py`** on PyPI (own
  versioning; keep Ofek/Soumagnac attribution). Publishing-ready; consumers can
  also `uv add git+https://github.com/sarhatabaot/catsHTM` without waiting on
  PyPI.
- **Phase 0 "working" target:** **staged** — synthetic HDF5 fixtures as the
  always-on suite; a separate **opt-in e2e** test that fetches one small real
  trixel, gated behind a marker/env flag.
- **Refactor scope:** **modularize incrementally** — split the monolith into a
  package (reader / store / registry / xmatch) while **preserving the public
  API** (`cone_search`, `xmatch_2cats`, …) so existing callers keep working.
- **Feature scope:** **do not expand toward the full upstream feature set now** —
  keep a lean, well-tested read + xmatch core (parity is a possible later stage).
- **Relationship to upstream:** the `catsHTM-py` fork is the sole forward line; we
  **do not merge back** to `maayane/catsHTM` (individual improvements may be
  backported by hand if useful).
- **Branch:** all rework lands on the **`modern`** branch, off `master`.

**Goals**
- G1. Get the package running on modern Python with a reproducible uv env.
- G2. Make catalogs **pluggable** — adding one is data/config, not editing a
  whitelist.
- G3. A real test suite: unit + full suite + staged e2e.
- G4. Self-hosted docs (11ty / liquid) under `docs/`.
- G5. uv as the build/dev tool; publishing-ready packaging.

**Non-goals (for now)**
- Reproducing the full 1.6 TB catalog set locally.
- A writer / catalog *builder* (upstream's `.mat`→HDF5 authoring path) unless §8
  decides parity is wanted.
- Proper-motion epoch propagation, variance/error columns (open, §8).

## 4. Phase 0 — get it working

1. **uv env + pyproject.** Author `pyproject.toml`, drop `setup.py`/egg-info,
   generate `uv.lock`. Reconcile the version (single source of truth).
2. **Modern Python floor.** Drop 2.7; target a current 3.x range. Fix any
   2/3-only idioms surfaced by the test run.
3. **Runnable cone_search.** Green `cone_search` against **synthetic** trixels
   (port marshal's `_write_catshtm` fixture builder).
4. **GLADE+ reachable.** Ensure the (soon-to-be-registry) catalog resolution no
   longer `raise`s on GLADE+ / arbitrary names — the concrete unblock that drove
   the marshal hack.
5. **Opt-in e2e.** One test that lazily fetches a single real trixel and asserts
   a real cone_search result, behind a pytest marker + env flag (network +
   `wao-data` mirror required; **TLS verification off** by default — the mirror
   serves an incomplete cert chain).

**Exit criteria:** `uv run pytest` green on synthetic; `uv run pytest -m e2e`
green when network is available.

## 5. Phase 1 — modularity (the centerpiece)

Replace `get_CatDir` + the `raise`-on-unknown whitelist with a **catalog
registry**: a catalog is a small descriptor (name, dir/URL template, column
map, trixels-per-file, match radius, TLS policy) that consumers can register
without editing library internals.

Reference shape from marshal `settings.py` (`GLADE_CATSHTM`, `GAIA_CATSHTM`,
`WISE_CATSHTM`) — one config shape, reader stays generic:

```
catalog = {
  "cat_name": "GLADEplus", "base_url": ".../GLADE/plus",
  "index_file": "...", "trixel_template": "...",
  "ncat_in_file": 100,            # from metadata, NOT a global
  "columns": {"ra": 0, "dec": 1, "pgc": 3, "z_helio": 22, "d_l": 27, ...},
  "match_radius_arcsec": 30, "verify_tls": False,
}
```

Rework items this phase resolves (carried from the handoff's "wrinkles"):
- **W1. `.mat` bypass vs parse.** Columns-as-config is the default path. Keep an
  *optional* `.mat` reader (`scipy.io.loadmat` v5 / `h5py` v7.3) for people who
  have the `_htmColCell.mat` and want auto-columns — but never required.
- **W2. `NcatinFile` per-catalog**, sourced from the descriptor/metadata, not a
  module global.
- **W3. Registry + entry-point plugin path** so third parties add catalogs from
  their own package.

### The "index layout" facts a modular reader must honor (from the format)

Index dataset name is **`<cat_name>_HTM`** (uppercase). 2D array `[field, mesh]`:
- rows **2..5**: child-mesh ("son") **1-based** indices; **NaN at a leaf**
- rows **6, 8, 10**: three pole **longitudes** [rad]
- rows **7, 9, 11**: three pole **latitudes** [rad]
- row **12**: number of sources in the mesh (>0 only at populated leaves)

Trixel addressing (easy to conflate):
- Leaf mesh id → `ds_id = leaf_id + 1` (upstream datasets are 1-based).
- Dataset name inside a file: `htm_%06d` using `ds_id`.
- File holding it: `<template> % file_id`, `file_id = floor(ds_id / ncat) * ncat`.
- Per-trixel data stored `[cols, sources]`, transposed to `[sources, cols]`.
- RA/Dec stored in **radians** in data rows.

## 6. Standards

### 6a. Testing — full suite + e2e
- **Unit:** the spherical geometry (`_cone_in_polysphere`, `_great_circle`),
  addressing math (`ds_id`/`file_id`), registry resolution.
- **Full suite:** cone_search + xmatch driven by **synthetic HDF5 fixtures**
  (marshal's `_write_catshtm` is the template — a one-source level-0 index +
  trixel, no download). Deterministic, always-on.
- **E2E:** opt-in, one real trixel via the lazy store, marker + env-gated.
- **Regression guard:** the validated marshal reference (350.90 Mpc, z=0.075,
  `J172506.19+285155.5`) as a known-answer test where feasible.

### 6b. Docs — self-hosted 11ty (liquid), under `docs/`
- Static site built with **Eleventy**, **liquid** templates, sourced from this
  design doc + API reference; deployed as a self-hosted (Pages) site.
- Content: format explainer, "add a catalog" guide (the modularity payoff),
  cone_search / xmatch API, install-via-uv/PyPI. `node` is available for the
  build.

### 6c. Tooling & publishing — uv
- **uv** for env, lockfile, running tasks, and build/publish.
- `pyproject.toml` (PEP 621), `uv.lock` committed.
- **Publishing-ready** as `catsHTM-py` on PyPI, but the primary consumption path
  can be `uv add git+https://github.com/sarhatabaot/catsHTM` — publishing is a
  convenience, not a gate.

## 7. Rework candidates / known traps (carry-forward)

1. **`.mat` column map** — bypassed by design; optional parser only (W1).
2. **`NcatinFile=100` hardcoded** — must be per-catalog (W2).
3. **Name synthesis.** catsHTM GLADE+ carries **no string cross-IDs**; marshal
   synthesizes an IAU designation `Jhhmmss.ss±ddmmss.s`, or `PGC {n}`. Relevant
   only to consumers that need names; keep as an optional helper.
4. **`dist_flag` is NOT a redshift gate.** The old flat-file pipeline dropped
   redshifts unless `dist_flag ∈ {2,3}`; catsHTM GLADE+ encodes it differently
   (validated reference has `z_helio=0.075` at `dist_flag=1`). **Copying the old
   threshold silently drops valid redshifts — known trap.**
5. **TLS off by default** (incomplete cert chain on `wao-data`). Flip if a
   better-provisioned mirror is used.
6. **Read-path completeness.** No writer, no PM epoch propagation, no
   variance/error columns yet (see §8).

## 8. Scope decisions (resolved) & later-stage candidates

Both former open questions are now settled (see §3):

- **Parity — deferred.** We are *not* expanding toward the full upstream feature
  set now. The near-term product is a lean, well-tested read + xmatch core.
  **Later-stage candidates** (explicitly out of scope for this rework): the
  catalog *builder*/writer path, `.mat` authoring, xmatch variants beyond the
  core, and additional bundled catalogs.
- **Upstream — no merge-back.** `catsHTM-py` is the sole forward line; we will not
  open PRs against `maayane/catsHTM`. Selected improvements *may* be backported by
  hand if they prove worth it.

No blocking open questions remain for Phase 0.

## 8a. Backlog / follow-ups

Deferred items surfaced during the rework (non-blocking):

- **Bulk / whole-catalog download.** Lazy `fetch=True` pulls only the trixels a
  query touches; some users want the opposite — prefetch an *entire* catalog (or a
  specific registry catalog) into `catalogs_dir` for offline use, a shared
  volume/cluster, or repeated wide-area queries. Add a `download_catalog(name,
  catalogs_dir, mirror_root=…, verify_tls=…)` that resolves the descriptor from the
  registry and uses `TrixelStore` to fetch the index, `.mat`, and every trixel file
  (ids `0 … N` stepped by `ncat_in_file`, `N` from `Number_of_trixels`). Wants
  progress reporting; resumability is largely free (the store skips cached files).
- **`.mat`-optional for xmatch.** `cone_search` builds column names from the
  registry when configured; `xmatch_2cats` still requires the `.mat` (headers come
  from `load_colcell`). Make xmatch use registry columns when available, like the
  reader.
- **Lint/format the moved legacy modules.** `reader.py` / `xmatch.py` / `ztf.py` /
  `simplify.py` are in the ruff ignore + format-exclude list (code moved verbatim
  from the monolith); clean them up module by module.

## 9. Authoritative files & references

**Upstream (this repo — to be reworked):**
- `catsHTM/script.py` — the monolith (cone_search, xmatch, HTM descent, `.mat`)
- `catsHTM/params.py` — templates + `NcatinFile` globals
- `catsHTM/celestial.py` — spherical geometry helpers
- `catsHTM/__init__.py` / `setup.py` — packaging + version drift

**Reference — the marshal "hack" (read-path we vendored):**
- `Marshal-1/marshal-app/marshal_app/ingest/catalogs/catshtm.py` — reader
- `…/catshtm_store.py` — lazy trixel store
- `…/conematch.py` — port + name/redshift mapping
- `…/marshal_app/settings.py` (`*_CATSHTM` blocks) — per-catalog config shape
- (copies stashed in this session's scratchpad for convenience)

**Decision record:**
- `Marshal-1/.../docs/decisions/0005-catalog-cone-search-and-catshtm.md`
