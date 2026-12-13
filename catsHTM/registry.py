"""Catalog registry — where a catalog's on-disk layout and columns are declared.

Replaces the hardcoded ``get_CatDir`` whitelist (DESIGN.md §5). A :class:`Catalog`
is a small descriptor; adding one is *data*, not editing library internals. Three
ways to make a catalog known:

* built-in — the legacy ``get_CatDir`` aliases plus GLADE+/Gaia-EDR3/WISE are
  seeded at import (see :func:`_seed_builtins`);
* in-process — call :func:`register` with your own :class:`Catalog`;
* plugin — ship a package exposing an entry point in group ``catshtm.catalogs``
  (a callable returning :class:`Catalog` objects); it is discovered at import.

An unknown name still resolves — to a default descriptor whose directory is the
name itself — with a warning, so nothing raises the way the old whitelist did.
"""

from __future__ import annotations

import warnings
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from importlib.metadata import entry_points

# Defaults mirror params.py (the historical module-level globals).
_INDEX_FILE_TEMPLATE = "%s_htm.hdf5"
_CAT_FILE_TEMPLATE = "%s_htm_%06d.hdf5"
_HTM_TEMPLATE = "htm_%06d"
_COLCELL_TEMPLATE = "%s_htmColCell.mat"
_NCAT_IN_FILE = 100

ENTRY_POINT_GROUP = "catshtm.catalogs"


@dataclass(frozen=True)
class Catalog:
    """Everything the reader needs to know about one catalog.

    Only ``name`` is required. ``cat_dir`` defaults to the name; ``columns`` (a
    ``{name: column_index}`` map) is optional and, when given, lets ``cone_search``
    skip the ``.mat`` column file entirely. ``base_url`` is the path under the mirror,
    and defaults to the directory.
    """

    name: str
    cat_dir: str | None = None
    ncat_in_file: int = _NCAT_IN_FILE
    columns: Mapping[str, int] | None = None
    base_url: str | None = None
    index_file_template: str = _INDEX_FILE_TEMPLATE
    cat_file_template: str = _CAT_FILE_TEMPLATE
    htm_template: str = _HTM_TEMPLATE
    colcell_template: str = _COLCELL_TEMPLATE

    @property
    def directory(self) -> str:
        """On-disk subdirectory for this catalog (defaults to its name)."""
        return self.cat_dir if self.cat_dir is not None else self.name


_REGISTRY: dict[str, Catalog] = {}
_warned_unknown: set[str] = set()


def register(catalog: Catalog, *, replace_existing: bool = True) -> None:
    """Add ``catalog`` to the registry. Raises if a different catalog is already
    registered under the same name and ``replace_existing`` is False."""
    if not isinstance(catalog, Catalog):
        raise TypeError(f"register() expects a Catalog, got {type(catalog).__name__}")
    if not replace_existing and catalog.name in _REGISTRY:
        raise ValueError(f"catalog {catalog.name!r} is already registered")
    _REGISTRY[catalog.name] = catalog


def is_registered(name: str) -> bool:
    return name in _REGISTRY


def get(name: str) -> Catalog:
    """Return the descriptor for ``name``. Unknown names resolve to a default
    descriptor (directory == name) with a one-time warning."""
    cat = _REGISTRY.get(name)
    if cat is not None:
        return cat
    if name not in _warned_unknown:
        _warned_unknown.add(name)
        warnings.warn(
            f"catsHTM: catalog {name!r} is not registered; assuming its on-disk "
            f"directory is {name!r} with {_NCAT_IN_FILE} trixels/file and no column "
            f"map. Register it with catsHTM.registry.register() to silence this.",
            stacklevel=2,
        )
    return Catalog(name=name)


def catalog_dir(name: str) -> str:
    """On-disk directory for ``name`` — the registry replacement for get_CatDir."""
    return get(name).directory


def ncat_in_file(name: str) -> int:
    """Trixels-per-file grouping for ``name`` (was the hardcoded 100)."""
    return get(name).ncat_in_file


def columns(name: str) -> Mapping[str, int] | None:
    """Configured column map for ``name`` (``None`` => fall back to the ``.mat``)."""
    return get(name).columns


def all_catalogs() -> dict[str, Catalog]:
    """A copy of the current registry, keyed by name."""
    return dict(_REGISTRY)


# --- built-in catalogs -----------------------------------------------------

# Legacy get_CatDir aliases: name -> on-disk directory (differs from the name).
_LEGACY_DIRS = {
    "TMASS": "2MASS",
    "TMASSxsc": "2MASSxsc",
    "DECaLS": "DECaLS/DR5",
    "GAIADR1": "GAIA/DR1",
    "GAIADR2": "GAIA/DR2",
    "GAIAEDR3": "GAIA/DRE3",
    "GALEX": "GALEX/DR6Plus7",
    "GALEXAIS": "GALEX/DR6Plus7",  # the name of its files on wao-data
    "HSCv2": "HST/HSCv2",
    "IPHAS": "IPHAS/DR2",
    "NEDz": "NED/20260512",  # NED/20180502, with other columns, up to 0.5.0
    "SDSSDR10": "SDSS/DR10",
    "SDSSoffset": "SDSS/DR14offset",
    "SpecSDSS": "SpecSDSS/DR14",
    "SAGE": "Spitzer/SAGE",
    "IRACgc": "Spitzer/IRACgc",
    "UKIDSS": "UKIDSS/DR10",
    "VISTAviking": "VISTA/Viking/DR2",
    "VSTatlas": "VST/ATLAS/DR3",
    "VSTkids": "VST/KiDS/DR3",
    "ztfSrcLCDR1": "./ZTF/SrcLCDR1",
    "ztfDR1var": "./ZTF/ztfDR1var",
}

# Catalogs added since, from wao-data's catalog page (2026-12-13), and three that
# wao-data serves without listing them there (AAVSO_VSX, CRTS_per_var, WDEDR3maincat):
# name -> its folder on wao-data, also used as its local directory.
_WAO_DATA_DIRS = {
    "AAVSO_VSX": "AAVSO_VSX",
    "CRTS_per_var": "CRTS_per_var",
    "DECaLS10": "DECaLS/DR10",
    "DESIdr1zpix": "DESI/dr1",
    "EuclidDR1": "EuclidDR1",
    "EuclidDR1deep": "EuclidDR1deep",
    "ForcedPhotList": "ForcedPhotList",
    "GAIADR3": "GAIA/DR3",
    "GAIADR3extraGal": "GAIA/DR3extraGal",
    "GAIADR3spec": "GAIA/DR3spec",
    "GAIADR3var": "GAIA/DR3var",
    "GAIADR4": "GAIA/DR4",
    "GAIADR419": "GAIA/DR4_19",
    "GAIADR4slim": "GAIA/DR4slim",
    "GAIADR4spec": "GAIA/DR4spec",
    "GLADEp": "GLADE/v1",
    "LoTSS_DR3": "LOFAR",
    "MergedCat": "MergedCat/V2",
    "PS1DR2": "PS1/DR2",
    "QSO1M": "QSO/Flesch2021",
    "SpecSDSSDR17": "SpecSDSS/DR17",
    "URAT1": "URAT1",
    "VLASSep1": "VLASS/ep1",
    "WDEDR3": "WD/WDEDR3",
    "WDEDR3maincat": "WD/WDEDR3v1",
    "unWISE": "unWISE",
}

# Legacy whitelist that mapped a name to itself (directory == name).
_LEGACY_PASSTHROUGH = [
    "AKARI",
    "APASS",
    "Cosmos",
    "FIRST",
    "NVSS",
    "PTFpc",
    "PGC",
    "ROSATfsc",
    "SkyMapper",
    "UCAC4",
    "WISE",
    "XMM",
    "NOAO",
]

# Science catalogs with column maps validated against the marshal reader (ADR 0005).
# ``base_url`` is the path under the wao-data mirror.
_BUILTIN_SCIENCE = [
    Catalog(
        name="GLADEplus",
        cat_dir="GLADEplus",
        base_url="GLADE/plus",
        columns={"ra": 0, "dec": 1, "pgc": 3, "z_helio": 22, "d_l": 27, "dist_flag": 29},
    ),
    Catalog(
        name="GAIAEDR3",
        cat_dir="GAIA/DRE3",
        base_url="GAIA/DRE3",
        columns={"ra": 0, "dec": 1, "plx": 5, "pmra": 7, "pmdec": 9, "mag_g": 15},
    ),
    Catalog(
        name="WISE",
        cat_dir="WISE",
        base_url="WISE",
        columns={"ra": 0, "dec": 1, "w1": 4, "w2": 8, "w3": 12},
    ),
]


def _seed_builtins() -> None:
    """Populate the registry with the legacy aliases and the science catalogs.
    Science descriptors win over a bare legacy alias of the same name (e.g. WISE,
    GAIAEDR3 gain their column maps)."""
    for name, directory in _LEGACY_DIRS.items():
        register(Catalog(name=name, cat_dir=directory))
    for name in _LEGACY_PASSTHROUGH:
        register(Catalog(name=name))
    for name, directory in _WAO_DATA_DIRS.items():
        register(Catalog(name=name, cat_dir=directory))
    register(Catalog(name="PS1", base_url="PS1/DR1"))  # kept in plain PS1/ locally
    for cat in _BUILTIN_SCIENCE:
        register(cat)


def _load_plugins() -> None:
    """Discover third-party catalogs advertised via the ``catshtm.catalogs`` entry
    point group. Each entry point is a callable returning a :class:`Catalog` or an
    iterable of them. A broken plugin warns; it never breaks import."""
    try:
        eps = entry_points(group=ENTRY_POINT_GROUP)
    except Exception as exc:  # pragma: no cover - entry_points shape varies by env
        warnings.warn(f"catsHTM: could not query catalog plugins: {exc}", stacklevel=2)
        return
    for ep in eps:
        try:
            produced = ep.load()()
            cats = produced if isinstance(produced, Iterable) else [produced]
            for cat in cats:
                register(cat)
        except Exception as exc:
            warnings.warn(
                f"catsHTM: catalog plugin {ep.name!r} failed to load: {exc}",
                stacklevel=2,
            )


_seed_builtins()
_load_plugins()
