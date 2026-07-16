"""Opt-in end-to-end cone search against the real GLADE+ catalog.

Gated: runs only when ``CATSHTM_E2E=1`` (needs network + the wao-data mirror).
Downloads just the GLADE+ index, its column map, and the single trixel file
covering the reference position — not the full catalog. Doubles as the
regression known-answer test: the marshal-validated host galaxy
``J172506.19+285155.5`` at 350.90 Mpc / z=0.075 (ADR 0005).

Run it with::

    CATSHTM_E2E=1 uv run pytest -m e2e

Downloads are cached between runs under ``$CATSHTM_E2E_CACHE`` (default: a
``catshtm-e2e`` dir in the system temp) so the ~26 MB trixel is fetched once.
The library itself is untouched — the fetch helper lives here, mirroring what a
proper trixel store (Phase 1) will do.
"""

from __future__ import annotations

import math
import os
import ssl
import tempfile
import urllib.request
from pathlib import Path

import numpy as np
import pytest

import catsHTM
from catsHTM import celestial

pytestmark = pytest.mark.e2e

if os.environ.get("CATSHTM_E2E") != "1":
    pytest.skip("set CATSHTM_E2E=1 to run the network e2e test", allow_module_level=True)

BASE_URL = "https://wao-data.org/catsHTM/GLADE/plus"
CAT = "GLADEplus"

# Marshal-validated reference host galaxy (J172506.19+285155.5).
REF_RA_DEG = 261.275792
REF_DEC_DEG = 28.865417
EXPECT_Z_HELIO = 0.075
EXPECT_D_L_MPC = 350.90
COL_RA, COL_DEC, COL_Z_HELIO, COL_D_L = 0, 1, 22, 27

# wao-data serves an incomplete cert chain (upstream wget uses --no-check-certificate).
_CTX = ssl._create_unverified_context()


def _cache_dir() -> Path:
    root = Path(os.environ.get("CATSHTM_E2E_CACHE", Path(tempfile.gettempdir()) / "catshtm-e2e"))
    (root / CAT).mkdir(parents=True, exist_ok=True)
    return root


def _fetch(cache: Path, name: str) -> Path:
    dst = cache / CAT / name
    if dst.exists() and dst.stat().st_size > 0:
        return dst
    req = urllib.request.Request(f"{BASE_URL}/{name}", headers={"User-Agent": "Mozilla/5.0"})
    tmp = dst.with_suffix(dst.suffix + ".tmp")
    with urllib.request.urlopen(req, timeout=180, context=_CTX) as r, tmp.open("wb") as out:
        while chunk := r.read(1 << 20):
            out.write(chunk)
    tmp.replace(dst)
    return dst


@pytest.fixture(scope="module")
def glade_reference():
    """Fetch the GLADE+ index + colmap + covering trixel, run the reference cone
    search, and return the nearest source row."""
    cache = _cache_dir()
    _fetch(cache, f"{CAT}_htm.hdf5")
    _fetch(cache, f"{CAT}_htmColCell.mat")

    ra, dec = math.radians(REF_RA_DEG), math.radians(REF_DEC_DEG)
    radius_rad = 30.0 / (180.0 / math.pi * 3600.0)

    # Which trixel file(s) cover the position? Fetch only those.
    ids = catsHTM.search_htm_ind(f"{CAT}_htm.hdf5", ra, dec, radius_rad, str(cache), CatDir=CAT)
    file_ids = sorted({int(np.floor((i + 1) / 100) * 100) for i in np.atleast_1d(ids)})
    assert file_ids, "reference position fell in no populated trixel"
    for fid in file_ids:
        _fetch(cache, f"{CAT}_htm_%06d.hdf5" % fid)

    catsHTM.script.d.clear()
    cat, _colcell, _colunits = catsHTM.cone_search(CAT, ra, dec, 30.0, catalogs_dir=str(cache))
    cat = np.atleast_2d(cat)
    assert cat.size, "cone search returned no sources at the reference position"

    sep = celestial.sphere_distance_fast(ra, dec, cat[:, COL_RA], cat[:, COL_DEC])
    nearest = cat[int(np.argmin(sep))]
    nearest_sep_arcsec = math.degrees(float(np.min(sep))) * 3600.0
    return nearest, nearest_sep_arcsec


def test_reference_host_is_recovered(glade_reference):
    nearest, sep_arcsec = glade_reference
    assert sep_arcsec < 1.0  # the galaxy sits essentially on the reference position


def test_reference_redshift_and_distance(glade_reference):
    nearest, _sep = glade_reference
    assert nearest[COL_Z_HELIO] == pytest.approx(EXPECT_Z_HELIO, abs=1e-3)
    assert nearest[COL_D_L] == pytest.approx(EXPECT_D_L_MPC, abs=1.0)
