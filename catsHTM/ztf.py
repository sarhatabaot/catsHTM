"""catsHTM ZTF light-curve access: read_ztf_HDF_matched.

Extracted from the historical script.py monolith (behaviour unchanged).
"""

import numpy as np

from . import class_HDF5

__all__ = ["read_ztf_HDF_matched"]


def read_ztf_HDF_matched(FieldID, Lines, ColCell=None, path=None):
    """
    Description: Read ZTF matched light curves from local HDF5 light curve files. The HDF5 files are distributed as part of the catsHTM catalogs.
     Input  : - ZTF field number.
              - [start end] lines to read. The lines for a given source are
                available in I1 and I2 in the 'ztfSrcLCDR1' catsHTM catalog.
              - ColCell'  - Column names for catalog.
                           Default is {'HMJD','Mag','MagErr','ColorCoef','Flags'}.
              - path to the data directory. Default is "."
     Output : - Catalog
              - ColCell
     By : Maayane Soumagnac. Trnslated from Eran O. Ofek's matlab routine with the same name
     URL : https://github.com/maayane/catsHTM; http://weizmann.ac.il/home/eofek/matlab/
     Example: Cat,ColCel=catsHTM.read_ztf_HDF_matched(815,[10,25],ColCell=None,path=path)
    """
    if ColCell is None:
        ColCell = np.array(["HMJD", "Mag", "MagErr", "ColorCoef", "Flags"])
    if path is None:
        path = "."

    FieldIDstring = f"{FieldID:06}"  # 'ztfLCDR1_%06d.hdf5'
    FileName = "ztfLCDR1_" + FieldIDstring + ".hdf5"

    Cati = class_HDF5.HDF5(path + "/" + FileName).load(
        dataset_name="/AllLC", numpy_array=True
    )  # ,Offset=[Lines[0],Lines[1]-Lines[0]+1])#,Block=[Lines[1]-Lines[0], Ncol-1])
    Cat = Cati.T
    Cat_cut = Cat[Lines[0] - 1 : Lines[1], :]

    return Cat_cut, ColCell
