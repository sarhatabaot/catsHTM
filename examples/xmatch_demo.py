"""Minimal xmatch_2cats demo.

Requires HDF5/HTM catalogs already downloaded under ``catalogs_dir``. See the
README for how to obtain them.
"""

import catsHTM

path = "../../data"  # directory holding the downloaded catalogs

# Cross-match FIRST against 2MASS-xsc within a 10 arcsec radius, saving results.
catsHTM.xmatch_2cats("FIRST", "TMASSxsc", catalogs_dir=path, Search_radius=10, save_results=True)
