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

from pathlib import Path

import numpy as np
import tqdm

from . import class_HDF5, locations, registry


def _trixel_file_ids(source_counts, ncat_in_file: int) -> list[int]:
    """Ids of the files of a catalog, given the number of sources in each trixel.

    Trixel ``id``, counting from 1, lives in file ``floor(id / ncat) * ncat``. Trixels
    without sources, whose count is 0 or NaN, aren't stored.
    """
    ids = np.flatnonzero(np.asarray(source_counts) > 0) + 1
    return np.unique(ids // ncat_in_file * ncat_in_file).tolist()


def download_catalog(
    name: str,
    catalogs_dir: str | None = None,
    *,
    mirror_root: str | None = None,
    verify_tls: bool = True,
    attempts: int = 6,
    progress: bool = True,
) -> int:
    """Download the whole catalog ``name`` into ``catalogs_dir``.

    Resolves ``name`` through the registry, then fetches its index, its ``.mat``
    column map (if the mirror has one), and every trixel file. Returns the number
    of files now present locally (downloaded or already cached). Already-cached
    files are skipped, so re-running resumes an interrupted download. If some files
    can't be downloaded, the rest are, and then a ``RuntimeError`` is raised.

    ``catalogs_dir`` defaults to the download folder of the first of the
    ``set_locations()`` that has the catalog or, if none were set, to ``./data``.

    ``mirror_root`` defaults to the built-in mirror. ``verify_tls=False`` skips the
    check of the mirror's TLS certificate.
    """
    cat = registry.get(name)
    catalogs_dir, trixel_store = locations.resolve(
        name,
        catalogs_dir,
        fetch=True,
        mirror_root=mirror_root,
        verify_tls=verify_tls,
        attempts=attempts,
    )
    if trixel_store is None:
        raise ValueError(
            f"catsHTM: searches use the {name} in {Path(catalogs_dir) / cat.directory}, which is "
            "one of your locations, so there is nothing to download. To download another copy, "
            "pass catalogs_dir."
        )

    fetched = 0
    # Index is required (it tells which files there are); the .mat is best-effort.
    index_file = cat.index_file_template % name
    if trixel_store.ensure(index_file) is not None:
        fetched += 1
    if trixel_store.ensure(cat.colcell_template % name, required=False) is not None:
        fetched += 1

    path = Path(catalogs_dir) / cat.directory / index_file
    index = class_HDF5.HDF5(str(path)).load(f"{name}_HTM", numpy_array=True)
    file_ids = _trixel_file_ids(index[12], cat.ncat_in_file)

    iterator = (
        tqdm.tqdm(file_ids, desc=f"catsHTM download {name}", unit="file") if progress else file_ids
    )
    missing = []
    for file_id in iterator:
        # Carry on after a failure, so one gap doesn't abort a long download.
        filename = cat.cat_file_template % (name, file_id)
        if trixel_store.ensure(filename, required=False) is not None:
            fetched += 1
        else:
            missing.append(filename)
    if missing:
        raise RuntimeError(
            f"catsHTM: {len(missing)} of {len(file_ids)} files of {name} could not be "
            f"downloaded: {', '.join(missing[:5])}{', ...' if len(missing) > 5 else ''}. "
            "Calling download_catalog again retries only those; if they fail again, the "
            "mirror may not have them."
        )
    return fetched
