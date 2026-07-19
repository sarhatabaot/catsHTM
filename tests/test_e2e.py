"""Opt-in end-to-end: real GLADE+ cone search via the on-demand trixel store.

Gated: runs only when ``CATSHTM_E2E=1`` (needs network + the wao-data mirror).
``cone_search(fetch=True)`` downloads just the GLADE+ index and the single
covering trixel into the cache dir and recovers the marshal-validated host galaxy
``J172506.19+285155.5`` (350.90 Mpc, z=0.075) — so this both proves the store
works against the real mirror and guards the known answer.

Run it with::

    CATSHTM_E2E=1 uv run pytest -m e2e

Downloads are cached under ``$CATSHTM_E2E_CACHE`` (default: a temp dir) so the
~26 MB trixel is fetched once.
"""

from __future__ import annotations

import math
import os
import tempfile
import warnings
from pathlib import Path

import numpy as np
import pytest

import catsHTM
from catsHTM import celestial

pytestmark = pytest.mark.e2e

if os.environ.get("CATSHTM_E2E") != "1":
    pytest.skip("set CATSHTM_E2E=1 to run the network e2e test", allow_module_level=True)

# Marshal-validated reference host galaxy (J172506.19+285155.5).
REF_RA_DEG = 261.275792
REF_DEC_DEG = 28.865417
EXPECT_Z_HELIO = 0.075
EXPECT_D_L_MPC = 350.90
COL_RA, COL_DEC, COL_Z_HELIO, COL_D_L = 0, 1, 22, 27


@pytest.fixture(scope="module")
def glade_reference():
    """Cone-search GLADE+ at the reference position, fetching on demand, and
    return the nearest source row plus its separation."""
    cache = Path(os.environ.get("CATSHTM_E2E_CACHE", Path(tempfile.gettempdir()) / "catshtm-e2e"))
    ra, dec = math.radians(REF_RA_DEG), math.radians(REF_DEC_DEG)
    catsHTM.script.d.clear()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # mirror's TLS-off warning
        cat, _colcell, _colunits = catsHTM.cone_search(
            "GLADEplus", ra, dec, 30.0, catalogs_dir=str(cache), fetch=True
        )
    cat = np.atleast_2d(cat)
    assert cat.size, "cone search returned no sources at the reference position"
    sep = celestial.sphere_distance_fast(ra, dec, cat[:, COL_RA], cat[:, COL_DEC])
    nearest = cat[int(np.argmin(sep))]
    nearest_sep_arcsec = math.degrees(float(np.min(sep))) * 3600.0
    return nearest, nearest_sep_arcsec


def test_reference_host_is_recovered(glade_reference):
    _nearest, sep_arcsec = glade_reference
    assert sep_arcsec < 1.0  # the galaxy sits essentially on the reference position


def test_reference_redshift_and_distance(glade_reference):
    nearest, _sep = glade_reference
    assert nearest[COL_Z_HELIO] == pytest.approx(EXPECT_Z_HELIO, abs=1e-3)
    assert nearest[COL_D_L] == pytest.approx(EXPECT_D_L_MPC, abs=1.0)
