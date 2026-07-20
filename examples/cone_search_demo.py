"""Minimal cone_search demo.

Requires HDF5/HTM catalogs already downloaded under ``catalogs_dir``. See the
README for how to obtain them.
"""

import catsHTM

path = "../../data"  # directory holding the downloaded catalogs

# Sources within 500 arcsec of (RA, Dec) = (0, 0) radians in the FIRST catalog.
cat, colcell, colunits = catsHTM.cone_search("FIRST", 0.0, 0.0, 500.0, catalogs_dir=path)
print(cat)
print(colcell)
