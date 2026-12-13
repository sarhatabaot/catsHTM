"""Write catsHTM catalogs: the files that ``cone_search`` and AstroPack read.

``create_catalog`` is the public entry point. It cleans the input (``catalog_input``),
then writes a table that is in memory (``files``) or one that is not (``external``).
"""

from __future__ import annotations

import os
import re
import shutil
import tempfile
from pathlib import Path

from . import catalog_input, external, files, htm, reader, registry, versions

__all__ = ["create_catalog"]


def create_catalog(
    data,
    name,
    out_dir,
    *,
    ra="ra",
    dec="dec",
    coord_units=None,
    column_names=None,
    column_units=None,
    htm_level="auto",
    overwrite=False,
    max_memory_gb=2,
    workers=1,
) -> Path:
    """Build a catsHTM catalog from a table, ready for ``cone_search``.

    The files are written to ``out_dir/name/``, so pass the same ``out_dir`` as
    ``catalogs_dir`` when searching. RA and Dec become the first two columns, in
    radians. A single table is held in memory; pass a sequence of tables to build a
    catalog larger than that.

    data : Astropy ``Table``, pandas ``DataFrame`` or 2-D array; or an iterable of
        them (a list, or a generator that reads one at a time), all with the same
        columns. Building from an iterable needs temporary disk space next to the
        catalog, as large as the catalog itself.
    name : catalog name; letters, digits and hyphens only.
    out_dir : directory that holds your catalogs.
    ra, dec : coordinate columns, by name or position.
    coord_units : ``"deg"`` or ``"rad"``; needed unless the columns have units.
    column_names : names of an array's columns.
    column_units : a list, or a dict of name to unit; a Table's own units by default.
    htm_level : 1-11, or ``"auto"`` to choose it from the number of sources. Use a
        higher level than automatic for a dense catalog of a small area.
    overwrite : replace an existing catalog of this name.
    max_memory_gb : for an iterable, how much of the catalog to sort in memory at a
        time. Reading a table, and finding its trixels, takes memory besides this.
    workers : for an iterable, how many CPU cores to use. Each also needs memory for
        another table.

    Returns the catalog's directory. If anything fails, an existing catalog is left
    as it was.
    """
    _check_name(name)
    if htm_level != "auto":
        htm.check_level(htm_level)
    if not max_memory_gb > 0:
        raise ValueError(f"max_memory_gb must be positive, not {max_memory_gb!r}")
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
        raise ValueError(f"workers must be a whole number from 1, not {workers!r}")
    out_dir = Path(out_dir)
    target = out_dir / name
    _check_target(target, name, overwrite)

    options = (ra, dec, coord_units, column_names, column_units)
    if catalog_input.is_chunks(data):
        rest = catalog_input.clean_chunks(data, *options)
        # Reading one finds most mistakes before anything is written.
        first = [next(rest)]

        def chunks():
            yield first.pop()  # popped so that it does not stay in memory
            yield from rest

        def write(work):
            (work / "runs").mkdir()
            try:
                external.write_catalog(
                    work / "new",
                    name,
                    chunks(),
                    htm_level,
                    work / "runs",
                    max_memory_gb * 1e9,
                    workers,
                )
            finally:
                shutil.rmtree(work / "runs", ignore_errors=True)
    else:
        sources = catalog_input.clean(data, *options)
        level = htm.choose_level(len(sources.data)) if htm_level == "auto" else htm_level

        def write(work):
            files.write_catalog(
                work / "new", name, sources.data, sources.names, sources.units, level
            )

    # Build beside the target, then rename: a half-written catalog is never visible.
    out_dir.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=f".{name}-", dir=out_dir))
    try:
        write(work)
        _swap_in(work / "new", target, work / "old")
    finally:
        # Keep the folder if it holds the only copy of the old catalog.
        if target.exists() or not (work / "old").exists():
            shutil.rmtree(work, ignore_errors=True)

    reader.clear_index_cache()
    registry.register(registry.Catalog(name=name))
    return target


def _check_name(name):
    if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9-]*", name):
        # an underscore would end the name early when the reader parses a filename
        raise ValueError(
            f"catalog name {name!r} may only have letters, digits and hyphens, "
            "and must not start with a hyphen"
        )
    if registry.is_registered(name) and registry.get(name) != registry.Catalog(name=name):
        raise ValueError(
            f"catalog name {name!r} is taken: it is registered with its own directory or columns"
        )


def _check_target(target, name, overwrite):
    if not (target.exists() or target.is_symlink()):
        return
    if not overwrite:
        raise FileExistsError(f"{target} already exists; pass overwrite=True to replace it")
    if target.is_symlink() or not target.is_dir():
        raise FileExistsError(f"{target} is not a plain directory; not replacing it")
    ours = re.compile(
        rf"{re.escape(name)}_htm(_\d{{6,}}\.hdf5|\.hdf5|ColCell\.mat)|{re.escape(versions.LOG)}"
    )
    foreign = sorted(p.name for p in target.iterdir() if not ours.fullmatch(p.name) or p.is_dir())
    if foreign:
        raise FileExistsError(
            f"{target} holds files that are not part of catalog {name!r} "
            f"({', '.join(foreign[:3])}); not replacing it"
        )


def _swap_in(new, target, old):
    """Move ``new`` to ``target``; what was there goes to ``old``, or back on failure."""
    replacing = target.exists()
    if replacing:
        os.rename(target, old)
    try:
        os.rename(new, target)
    except BaseException:
        if replacing:
            os.rename(old, target)
        raise
