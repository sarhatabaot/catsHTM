"""Backward-compatible facade for the catsHTM implementation.

The historical monolith was split into focused modules:

* ``reader.py``   — cone search, HTM tree descent, index/trixel loading
* ``xmatch.py``   — cross-matching (xmatch_2cats and helpers)
* ``ztf.py``      — ZTF light-curve access
* ``builder.py``  — building catalogs (create_catalog)
* ``simplify.py`` — small nested-list helpers
* ``store.py`` / ``registry.py`` — on-demand fetch + catalog registry
* ``locations.py`` — where to find catalogs (set_locations)
* ``match.py``    — matching a list of objects against catalogs (match_objects)

This module re-exports the public API plus the few helpers historically reached
as ``catsHTM.script.<name>``, so both ``import catsHTM`` and
``from catsHTM.script import ...`` keep working.
"""

from . import reader as _reader
from . import xmatch as _xmatch
from . import ztf as _ztf
from .builder import create_catalog  # noqa: F401
from .download import download_catalog  # noqa: F401
from .locations import clear_downloads, locate, set_locations  # noqa: F401
from .match import match_objects  # noqa: F401
from .reader import *  # noqa: F401,F403

# Non-public helpers historically reachable as catsHTM.script.<name> (and used by
# the test suite): keep them importable from here.
from .reader import (  # noqa: F401
    Number_of_trixels,
    _build_colcell,
    bin_sear,
    d,
    get_CatDir,
    get_file_dataset_from_trixel_id,
    get_index_filename,
    load_HTM_ind,
)
from .simplify import simplify2, simplify3, simplify_list  # noqa: F401
from .xmatch import *  # noqa: F401,F403
from .xmatch import Save_cross_matched_catalogs  # noqa: F401
from .ztf import *  # noqa: F401,F403

__all__ = (
    list(_reader.__all__)
    + list(_xmatch.__all__)
    + list(_ztf.__all__)
    + ["simplify_list", "simplify2", "simplify3", "download_catalog", "create_catalog"]
    + ["set_locations", "locate", "clear_downloads", "match_objects"]
)
