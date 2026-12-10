"""Where to find catalogs: folders and download servers, in order of preference.

:func:`set_locations` lists them once, so that searches need no ``catalogs_dir``. Each
catalog comes whole from the first location that has it: copies are never mixed.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import urlsplit

from . import registry, store, versions

__all__ = ["set_locations", "locate", "clear_downloads", "CatalogLocation"]

DEFAULT_DIR = "./data"
DEFAULT_CACHE = "~/.cache/catsHTM"


@dataclass(frozen=True)
class CatalogLocation:
    """The copy of a catalog that searches use: the folder its files are in and, if
    they are downloaded there as needed, the server they come from."""

    name: str
    directory: Path
    url: str | None = None


_locations: list[str | Path] = []  # a str is the address of a server, a Path a folder
_cache_dir = Path(DEFAULT_CACHE)
_absent: set[tuple[str, str]] = set()  # (server, catalog) not found this session


def set_locations(locations, *, cache_dir=DEFAULT_CACHE) -> None:
    """Set where to look for catalogs, for the rest of the session.

    ``locations`` lists folders and servers (``https://...``), in order of preference.
    Each catalog comes from the first one that has it. An empty list undoes this.

    Files from servers are downloaded as needed, to a folder of their own in
    ``cache_dir``. Folders are only read.

    Passing ``catalogs_dir`` to a function overrides the list for that call.
    """
    global _cache_dir
    if isinstance(locations, str | os.PathLike):
        locations = [locations]
    parsed = [_parse(location) for location in locations]
    _cache_dir = Path(os.path.abspath(Path(cache_dir).expanduser()))
    _locations[:] = parsed
    _absent.clear()


def locate(name: str, *, verify_tls: bool = True) -> CatalogLocation:
    """Which copy of the catalog ``name`` searches use, if given no ``catalogs_dir``.

    If it is on a server, this downloads its index file. Raises ``FileNotFoundError`` if
    no location has the catalog.
    """
    catalogs_dir, files = resolve(name, verify_tls=verify_tls)
    cat = registry.get(name)
    directory = Path(catalogs_dir) / cat.directory
    if not _has(catalogs_dir, cat):
        raise FileNotFoundError(f"catsHTM: no catalog {name!r} in {directory}")
    return CatalogLocation(name, directory, None if files is None else files.base_url)


def clear_downloads(name: str, catalogs_dir=None) -> int:
    """Delete the downloaded files of the catalog ``name``, and return how many.

    They are deleted from ``catalogs_dir`` or, by default, from the download folders of
    the servers in :func:`set_locations`, or ``./data`` if no locations are set. Only
    files that were downloaded by version 0.5 or later are deleted.
    """
    from . import reader  # which imports this module

    if catalogs_dir is not None or not _locations:
        folders = [Path(DEFAULT_DIR if catalogs_dir is None else catalogs_dir)]
    else:
        folders = [_download_dir(loc) for loc in _locations if not isinstance(loc, Path)]
    directory = registry.get(name).directory
    deleted = sum(versions.clear(folder / directory) for folder in folders)
    store._unchanged.clear()
    store._published.clear()
    reader.clear_index_cache()
    return deleted


def resolve(name, catalogs_dir=None, *, fetch=False, mirror_root=None, **store_options):
    """Where to read the catalog ``name``, from the arguments of a search.

    Returns the directory that holds the catalog's own directory, and the
    ``TrixelStore`` to get missing files from (``None``: don't download any).
    """
    cat = registry.get(name)
    if catalogs_dir is None and _locations:
        if mirror_root is not None:
            raise ValueError(
                "catsHTM: mirror_root can't be combined with set_locations(): add the server "
                "to the locations, or pass catalogs_dir too"
            )
        return _first_with(cat, store_options)

    catalogs_dir = DEFAULT_DIR if catalogs_dir is None else os.fspath(catalogs_dir)
    if not fetch:
        return catalogs_dir, None
    mirror_root = store.DEFAULT_MIRROR_ROOT if mirror_root is None else mirror_root
    return catalogs_dir, store.TrixelStore.from_catalog(
        cat, catalogs_dir, mirror_root, **store_options
    )


def _first_with(cat, store_options):
    for location in _locations:
        if isinstance(location, Path):
            if not location.is_dir():  # e.g. a drive that isn't mounted
                raise FileNotFoundError(f"catsHTM: location {location} is not a folder")
            if _has(location, cat):
                return str(location), None
        elif (location, cat.name) not in _absent:
            directory = _download_dir(location)
            files = store.TrixelStore.from_catalog(cat, directory, location, **store_options)
            try:
                files.ensure(_index_file(cat))
            except FileNotFoundError:
                _absent.add((location, cat.name))
            else:
                return str(directory), files
    tried = ", ".join(str(location) for location in _locations)
    raise FileNotFoundError(f"catsHTM: no catalog {cat.name!r} in any of the locations: {tried}")


def _parse(location):
    text = os.fspath(location)
    if "://" in text:
        url = urlsplit(text)
        if url.scheme not in ("http", "https") or not url.hostname:
            raise ValueError(f"catsHTM: {text!r} is not a folder or an http(s):// address")
        return text.rstrip("/")
    folder = Path(os.path.abspath(Path(text).expanduser()))  # so that chdir doesn't matter
    if not folder.is_dir():
        raise FileNotFoundError(f"catsHTM: location {folder} is not a folder")
    return folder


def _download_dir(server):
    """The folder for downloads from ``server``: one each, named after its address."""
    url = urlsplit(server)
    host = url.hostname if url.port is None else f"{url.hostname}_{url.port}"
    return _cache_dir.joinpath(host, *(p for p in url.path.split("/") if p not in ("", ".", "..")))


def _index_file(cat):
    return cat.index_file_template % cat.name


def _has(catalogs_dir, cat):
    return (Path(catalogs_dir) / cat.directory / _index_file(cat)).is_file()
