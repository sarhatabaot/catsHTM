"""Whole-catalog download.

Prefetch an entire catalog (its index, column map, and every trixel file) into a
local directory. This complements the per-query lazy fetch
(``cone_search``/``xmatch_2cats`` with ``fetch=True``) for offline use, staging on
a shared volume or cluster, or repeated wide-area queries.

Downloads are resumable: files already present are skipped, so an interrupted run
picks up where it left off. **Full catalogs are large** (up to ~1 TB each) — prefer
on-demand fetch unless you genuinely need the whole catalog.
"""

from __future__ import annotations

import tqdm

from . import reader, registry, store


def _trixel_file_ids(n_trixels: int, ncat_in_file: int) -> range:
    """File ids for a catalog with ``n_trixels`` trixels grouped ``ncat_in_file``
    per file: ``0, ncat, 2*ncat, …`` up to the file holding the last trixel.

    Trixel dataset ids run ``1..n_trixels`` and a dataset lives in file
    ``floor(id / ncat) * ncat``, so the distinct file ids are the multiples of
    ``ncat`` from 0 up to ``floor(n_trixels / ncat) * ncat``.
    """
    last_file = (int(n_trixels) // ncat_in_file) * ncat_in_file
    return range(0, last_file + 1, ncat_in_file)


def download_catalog(
    name: str,
    catalogs_dir: str = "./data",
    *,
    mirror_root: str | None = None,
    verify_tls: bool = False,
    attempts: int = 6,
    progress: bool = True,
) -> int:
    """Download the whole catalog ``name`` into ``catalogs_dir``.

    Resolves ``name`` through the registry, then fetches its index, its ``.mat``
    column map (if the mirror has one), and every trixel file. Returns the number
    of files now present locally (downloaded or already cached). Already-cached
    files are skipped, so re-running resumes an interrupted download.

    ``mirror_root`` defaults to the built-in mirror; ``verify_tls`` defaults to
    ``False`` because that mirror serves an incomplete certificate chain.
    """
    cat = registry.get(name)
    mirror = store.DEFAULT_MIRROR_ROOT if mirror_root is None else mirror_root
    trixel_store = store.TrixelStore.from_catalog(
        cat, catalogs_dir, mirror, verify_tls=verify_tls, attempts=attempts
    )

    fetched = 0
    # Index is required (we need it to count the trixels); the .mat is best-effort.
    if trixel_store.ensure(cat.index_file_template % name) is not None:
        fetched += 1
    if trixel_store.ensure(cat.colcell_template % name, required=False) is not None:
        fetched += 1

    n_trixels = reader.Number_of_trixels(name, catalogs_dir=catalogs_dir, CatDir=cat.directory)
    file_ids = _trixel_file_ids(n_trixels, cat.ncat_in_file)

    iterator = (
        tqdm.tqdm(file_ids, desc=f"catsHTM download {name}", unit="file") if progress else file_ids
    )
    for file_id in iterator:
        # Individual files are best-effort so one gap doesn't abort a long download.
        if trixel_store.ensure(cat.cat_file_template % (name, file_id), required=False) is not None:
            fetched += 1
    return fetched
