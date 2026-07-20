"""catsHTM read path: cone search, HTM tree descent, and index/trixel loading.

Extracted from the historical script.py monolith (behaviour unchanged). The public
entry points are re-exported from the package top level (import catsHTM) and, for
backward compatibility, from catsHTM.script.
"""

import math
import os.path
import warnings

import numpy as np
import scipy.io as sio

from . import celestial, class_HDF5, params, registry, store

# Cache of loaded index-file arrays (keyed by <cat>_HTM) so the same index is not
# reloaded repeatedly, e.g. within a loop. See search_htm_ind.
d = dict()

__all__ = [
    "cone_search",
    "search_htm_ind",
    "search_sortedlat",
    "htm_search_cone",
    "load_trix_by_ind",
    "load_colcell",
    "mfind_bin",
]


def get_CatDir(CatName):
    """Return a catalog's on-disk directory.

    Phase 1: this now delegates to the catalog registry (``catsHTM.registry``),
    which carries the former hardcoded aliases (TMASS -> 2MASS, ...) as data and
    lets callers register new catalogs without editing this function (DESIGN.md
    §5). Kept as a public shim for code that imports it directly. Unknown names
    resolve to a directory equal to the name, with a one-time warning."""
    return registry.catalog_dir(CatName)


def _build_colcell(Ncol, cfg_columns, mat):
    """Build the (ColCell, ColUnits) name arrays returned by cone_search.

    Priority: a configured ``{name: index}`` column map (Phase 1, no MATLAB), then
    a loaded ``.mat`` (historical), then synthesized generic names. ``Ncol`` is the
    number of columns to produce (the data width when the cone held sources)."""
    Ncol = int(Ncol)
    ColCell = np.empty((Ncol), dtype=object)
    ColUnits = np.empty((Ncol), dtype=object)

    if cfg_columns is not None:
        rev = {int(idx): name for name, idx in cfg_columns.items()}
        for i in range(Ncol):
            ColCell[i] = rev.get(i, f"col{i}")
            ColUnits[i] = " "
        return ColCell, ColUnits

    if mat is not None:
        if np.shape(mat["ColCell"])[1] > np.shape(mat["ColCell"])[0]:
            for i in range(min(Ncol, np.shape(mat["ColCell"])[1])):
                ColCell[i] = str(mat["ColCell"][0, i][0])
        else:  # rare cases: Cosmos and TMASSxsc
            for i in range(min(Ncol, np.shape(mat["ColCell"])[0])):
                ColCell[i] = str(mat["ColCell"][i][0][0])
        for i in range(min(Ncol, np.shape(mat["ColUnits"])[1])):
            ColUnits[i] = str(mat["ColUnits"][0, i][0]) if len(mat["ColUnits"][0, i]) > 0 else " "
        return ColCell, ColUnits

    for i in range(Ncol):
        ColCell[i] = f"col{i}"
        ColUnits[i] = " "
    return ColCell, ColUnits


def cone_search(
    CatName,
    RA,
    Dec,
    Radius,
    catalogs_dir="./data",
    RadiusUnits="arcsec",
    IndexFileTemplate=params.IndexFileTemplate,
    CatFileTemplate=params.CatFileTemplate,
    htmTemplate=params.htmTemplate,
    NcatinFile=None,
    IndexVarname=None,
    ColRa=0,
    ColDec=1,
    OnlyCone=True,
    ColCelFile=params.ColCelFile,
    OutType="np_array",
    fetch=False,
    mirror_root=None,
    verify_tls=False,
    verbose=False,
):
    """Description: Perform a cone search around RA/Dec on a local catalog in HDF5 format sorted into HTM.
    Input  : - Catalog name (e.g., 'GAIADR1').
            - J2000.0 R.A. [radians, [H M S], or sexagesimal string].
            - J2000.0 Dec. [radians, [sign D M S], or sexagesimal string].
            - Search radius [arcsec].
            - Optionnal:RadiusUnits - Radius units. Default is 'arcsec'. DO NOT CHANGE THIS DEFAULT
                        IndexFileTemplate - Index Catalog name template. Default is '%s_htm.hdf5'.
                        CatFileTemplate - Catalog name template. Default is '%s_htm_%06d.hdf5'.
                        htmTemplate - HTM dataset template name. Default is 'htm_%06d'.
                        NcatInFile  - Maximum number of Datasets in file.Default is 100.
                        IndexVarName - Default is None.
                        ColRA       - Default is 1.
                        ColDec      - Default is2.
                        OnlyCone    - Return only sources within cone. If false will return also some objects outside cone. Default is true.
                        ColCellFile - Default is '%s_htmColCell.mat'.
                        fetch       - If True, download the index and covering trixel files from the catalog mirror into catalogs_dir on demand. Default is False (use local files only).
                        mirror_root - Base URL of the mirror to fetch from. Default is the wao-data mirror.
                        verify_tls  - Verify TLS certificates when fetching. Default is False (the default mirror serves an incomplete certificate chain).
    By : Maayane Soumagnac (original Matlab function by Eran Ofek)            Feb 2018
    Output  : a numpy array where each line is the catalog line for the sources inside the cone"""
    # start_time=time.time()
    if verbose:
        print("*************")
        print(
            f"Catalog: {CatName}; cone radius: {Radius} arcsec; cone center: (RA,DEC)=({RA},{Dec})"
        )
        print("*************")

    root_to_data = catalogs_dir + "/"
    CatDir = get_CatDir(CatName)

    # Phase 1: per-catalog trixel grouping and column map come from the registry.
    if NcatinFile is None:
        NcatinFile = registry.ncat_in_file(CatName)
    cfg_columns = registry.columns(CatName)

    # Phase 2: optional on-demand fetch of the index + covering trixels from the
    # catalog mirror into catalogs_dir. Off by default (local files only).
    _store = None
    if fetch:
        _store = store.TrixelStore.from_catalog(
            registry.get(CatName),
            catalogs_dir,
            store.DEFAULT_MIRROR_ROOT if mirror_root is None else mirror_root,
            verify_tls=verify_tls,
        )

    Rad = 180.0 / math.pi

    # if RadiusUnits=='arcsec':
    Radius = Radius / (Rad * 3600)  # converts arcsec radius into radians radius

    ColCelFile = ColCelFile % CatName
    IndexFilename = IndexFileTemplate % CatName

    # Where do output column names come from? (1) the descriptor's column map, no
    # MATLAB needed; (2) the <cat>_htmColCell.mat if present (historical); (3)
    # synthesized generic names. This replaces the old hard FileNotFoundError.
    mat = None
    colcell_path = root_to_data + CatDir + "/" + ColCelFile
    if cfg_columns is None:
        if _store is not None:
            _store.ensure(ColCelFile, required=False)  # best-effort; the mirror may lack it
        if os.path.isfile(colcell_path):
            try:
                mat = sio.loadmat(colcell_path)
            except Exception:
                if verbose:
                    print(
                        f"sio.loadmat did not work for opening {colcell_path}, I am trying hdf5storage.loadmat"
                    )
                import hdf5storage  # lazy: only needed for the rare v7.3 .mat fallback

                mat = hdf5storage.loadmat(colcell_path)
        else:
            warnings.warn(
                f"catsHTM: no column map for {CatName!r} (descriptor has no columns and {ColCelFile} is "
                "absent); returning generic column names.",
                stacklevel=2,
            )
    ### computes the list of index of the trixels which intercept the cone
    if _store is not None:
        _store.ensure(IndexFilename)
    ID = search_htm_ind(
        IndexFilename,
        RA,
        Dec,
        Radius,
        catalogs_dir,
        VarName=IndexVarname,
        CatDir=CatDir,
        verbose=verbose,
    )  # list of IDs of winners leaf
    ### computes the catalog with the sources located in those trixels
    ID_matlab = ID + 1
    FileID = np.floor(ID_matlab / NcatinFile) * NcatinFile
    Nid = len(ID_matlab)  # number of leaf intercepting the circle

    if Nid == 0:  # if none of the catalog's trixel intercept the cone
        if verbose:
            print("INFO: the cone does not intercept the catalog")
        cat_onlycone = np.array([])
    else:
        if _store is not None:
            for fid in dict.fromkeys(int(f) for f in FileID):  # unique file ids, once each
                _store.ensure(CatFileTemplate % (CatName, fid))
        FileName_0 = CatFileTemplate % (CatName, FileID[0])
        DataName_0 = htmTemplate % ID_matlab[0]
        cat = (
            class_HDF5.HDF5(root_to_data + CatDir + "/" + FileName_0)
            .load(DataName_0, numpy_array=True)
            .T
        )
        # print('shape of cat is',np.shape(cat))
        for Iid in range(Nid)[1:]:
            FileName = CatFileTemplate % (CatName, FileID[Iid])
            DataName = htmTemplate % ID_matlab[Iid]

            cat = np.vstack(
                (
                    cat,
                    class_HDF5.HDF5(root_to_data + CatDir + "/" + FileName)
                    .load(DataName, numpy_array=True)
                    .T,
                )
            )
        # if OnlyCone==True:
        D = celestial.sphere_distance_fast(RA, Dec, cat[:, ColRa], cat[:, ColDec])  # [0]
        cat_onlycone = cat[D < Radius, :]

    # Number of columns for the name arrays: the data width when the cone held
    # sources, else the widest known column index, else nothing.
    if getattr(cat_onlycone, "ndim", 0) > 1:
        Ncol = np.shape(cat_onlycone)[1]
    elif mat is not None:
        Ncol = max(np.shape(mat["ColCell"]))
    elif cfg_columns is not None:
        Ncol = max(cfg_columns.values()) + 1
    else:
        Ncol = 0

    ColCell, ColUnits = _build_colcell(Ncol, cfg_columns, mat)
    return cat_onlycone, ColCell, ColUnits


def search_sortedlat(Cat, Long, Lat, Radius):
    """Description: .
    Input  : - Catalog name (e.g., 'GAIADR1').
            -
            -
            -
            - Optionnal:-Radius [arcsec]: default is 2 arcsec
    By : Maayane Soumagnac (original Matlab function by Eran Ofek)            Oct 2020
    Output  :"""
    Ncat = np.shape(Cat)[0]
    Inear = mfind_bin(Cat[:, 1], [Lat - Radius, Lat + Radius])
    Ilow = float(Inear[0])
    Ihigh = min(Ncat, float(Inear[1] + 1))  # add 1 because of the way mfind_bin works
    # print('Ihigh',Ihigh)#ok
    # print('Ilow',Ilow)#ok
    Dist = celestial.sphere_dist_fast(
        Long, Lat, Cat[int(Ilow - 1) : int(Ihigh), 0], Cat[int(Ilow - 1) : int(Ihigh), 1]
    )[0]
    # print('Dist is',Dist)
    Ind = Ilow - 1 + np.argwhere(Dist <= Radius)
    return Ind


def search_htm_ind(Filename, Long, Lat, Radius, path, VarName=None, CatDir=None, verbose=False):
    """Description: wrapper of htm_search_cone, which select from the vector outputed by htm_search_cone only the
    triangles where there are actually sources.
            Input  : - Filename: the name of the index_file, e.g. FIRST_htm.hdf5
            Output :
            By : Maayane Soumagnac (original Matlab function by Eran Ofek)            Feb 2018

    """
    if VarName is None:
        cat_name = Filename.split("_")[0]
        VarName = cat_name + "_HTM"

    if VarName not in list(d.values()):
        if verbose:
            print(f"I have not seen the index file corresponding to {VarName} yet")
        DataHTM_indexfile = class_HDF5.HDF5(path + "/" + CatDir + "/" + Filename).load(
            VarName, numpy_array=True
        )  # load the indexfile content
        d[str(VarName) + "_name"] = VarName
        d[str(VarName) + "_array"] = DataHTM_indexfile
    else:
        if verbose:
            print(f"I have already loaded the index file corresponding to {VarName}")
        DataHTM_indexfile = d[str(VarName) + "_array"]

    """
    #A working alternative to the dictionnay d, with globals()
    if VarName not in list(globals().values()):
        if verbose==True:
            print('I have not see the index file corresponding to {0} yet'.format(VarName))
        print(path + '/' + CatDir + '/' + Filename)
        print(VarName)
        DataHTM_indexfile = class_HDF5.HDF5(path + '/' + CatDir + '/' + Filename).load(VarName,
                                                                                   numpy_array=True)  # load the indexfile content

        globals()[str(VarName)+'_name'] = VarName
        globals()[str(VarName)+'_array']= DataHTM_indexfile

    else:
        if verbose==True:
            print('I have already loaded the index file corresponding to {0}'.format(VarName))
        DataHTM_indexfile = globals()[str(VarName)+'_array']
    """
    ID = htm_search_cone(
        DataHTM_indexfile, Long, Lat, Radius
    )  # ,Son_index=Son_index,PolesLong_index=PolesLong_index,PolesLat_index=PolesLat_index) # returns a list of the ID of the winners mesh, i.e. the meshes that intercept the circle

    ID_array = np.array(ID)
    ID_w_sources = ID_array[DataHTM_indexfile[12, ID] > 0]  # ou l inverse?
    return ID_w_sources


def htm_search_cone(
    IndexFile_data,
    Long,
    Lat,
    Radius,
    Ind=None,
    # These np.arange defaults are evaluated once and only ever read (never
    # mutated), so the usual "mutable default argument" hazard does not apply.
    Son_index=np.arange(2, 6),  # noqa: B008
    PolesLong_index=np.arange(6, 11, 2),  # noqa: B008
    PolesLat_index=np.arange(7, 12, 2),  # noqa: B008
):
    # print('I am running htm_search_cone')
    """Description: Search for all HTM leafs intersecting a small circles
    Input  :-Either a table of HTM data or an open HDF5 object in which the HTM data is stored
            -Longitude (radians) to search
            -Latitutde (radians) to search
            -Radius of the small circle
    Output : a vector of indexes of the winner(s):the "adress" in the indexfile of the smallest leaf(s) intercepting the cone
    By : Maayane Soumagnac (original Matlab function by Eran Ofek)            Feb 2018

    """
    if Ind is None:
        Sons = np.arange(8)
    else:
        Sons = Ind.astype(int)
    ID = []
    Nsons = len(Sons)
    PolesLong = np.zeros(
        (3, Nsons)
    )  # 3 lines, Nsons colomns, on veut mettre a chaque colomne les longitudes des poles du mesh
    PolesLat = np.zeros((3, Nsons))  # 3 lignes, Nsons colomnes

    for i in range(Nsons):  # OPTIMIZE
        PolesLong[:, i] = IndexFile_data[
            PolesLong_index[:], Sons[i]
        ]  # array where each colomn is the 3 poles longitudes of a son mesh HERE: THIS? OR INVERSE?
        PolesLat[:, i] = IndexFile_data[
            PolesLat_index[:], Sons[i]
        ]  # array where each colomn is the 3 poles latitude of a son mesh HERE: THIS? OR INVERSE?

    Flag = celestial.cone_in_polysphere(
        PolesLong, PolesLat, Long, Lat, Radius
    )  # check if the cone intercept any of the sons meshes

    for i in range(Nsons):  # OPTIMIZABLE?
        if Flag[i] == 1:  # i.e. if the cone overlap the son with index i
            if np.isnan(
                IndexFile_data[Son_index[:], Sons[i]]
            ).all():  # there are nans in the index_file at the son's index, which means the data is where you are and you cannot go further in the tree
                ID.append(Sons[i])
            else:
                Ind = IndexFile_data[Son_index[:], Sons[i]] - 1.0
                # RECURION IS HERE
                ID.extend(htm_search_cone(IndexFile_data, Long, Lat, Radius, Ind=Ind))

    return ID


def get_index_filename(CatName):
    """Description: gets the name of the index file for
    Input  :- Catalog basename (e.g. 'PS1')
    Output :-name of the index filename : <CatBaseName>_htm.hdf5 (carefull! in the paper we wrote this as  <CatBaseName>_htm_ind.hdf5) (e.g. 'PS1_htm.hdf5')
            -a string <CatBaseName>_HTM (e.g. 'PS1_HTM'), which is the key of the dataset, in the HDF5 file, that contains the 2 columns of the index file
    example: [IndexFileName,IndexVarName]=catsHTM.get_index_filename('PS1')
    By : Maayane Soumagnac (original Matlab function by Eran Ofek)            August 2018
    """
    IndexFileName = CatName + "_htm.hdf5"
    IndexVarName = CatName + "_HTM"
    return IndexFileName, IndexVarName


def load_HTM_ind(Filename, VarName, catalogs_dir="./data", CatDir=None):
    """Description: load the content of the catalog index file into a dictionnary
    Input  :- index file: an HDF5 file which exists per catalog, containing a 2D array with as many columns as trixels (the index=the column indixe+1: index1 is in columns 0)and each line being:
    [level,Father index,son1 index,son2 index,son3 index,son4 index, Pole1 long, Pole1 lat,Pole2 long, Pole2 lat,Pole3 long, Pole3 lat, either Nan or the data].
            - The name of the dataset with the actual 2D array stored in the index file. Default is '<CatName>_HTM'
    Output :- A list of N_trixels dictionnaries containing the 2D matrix info
    example:
    By : Maayane Soumagnac (original Matlab function by Eran Ofek)            August 2018"""
    # print('I am looking for the data in',catalogs_dir + '/' + CatDir + '/' +Filename)
    Data = class_HDF5.HDF5(catalogs_dir + "/" + CatDir + "/" + Filename).load(
        VarName, numpy_array=True
    )  # as many columns as trixels, 13 lines with:
    #  [index,Father index,son1 index,son2 index,son3 index,son4 index, Pole1 long, Pole1 lat,Pole2 long, Pole2 lat,Pole3 long, Pole3 lat, either Nan or the data]
    N_trixels = np.shape(Data)[1]
    # print('there are {0} trixels'.format(N_trixels))
    # load this data into a dictionnaries
    # each trixel is a dictionnary
    HTM_list = []  # will end up being a list of N_trixels dictionnaries
    for i in range(N_trixels):
        trixel = dict()
        trixel["level"] = Data[0, i]  # line 1 of column 0
        if np.isnan(np.array(Data[1, i])).all():
            trixel["father"] = []
        else:
            trixel["father"] = Data[1, i]
        if np.isnan(np.array(Data[2, i])).all():
            trixel["son"] = []
        else:
            trixel["son"] = Data[2:6, i]
        trixel["PolesCoo"] = np.zeros((3, 2))
        trixel["PolesCoo"][0, 0] = Data[6, i]
        trixel["PolesCoo"][0, 1] = Data[7, i]
        trixel["PolesCoo"][1, 0] = Data[8, i]
        trixel["PolesCoo"][1, 1] = Data[9, i]
        trixel["PolesCoo"][2, 0] = Data[10, i]
        trixel["PolesCoo"][2, 1] = Data[11, i]
        trixel["Nsrc"] = Data[12, i]
        HTM_list.append(trixel)
    return HTM_list, Data


def load_colcell(CatDir, CatName):
    ColCelFile = CatDir + "/" + CatName + "_htmColCell.mat"
    test = sio.loadmat(ColCelFile)
    if np.shape(test["ColCell"])[1] < np.shape(test["ColCell"])[0]:
        # test=test.transpose()
        Ncol = np.shape(test["ColCell"])[0]
    else:
        Ncol = np.shape(test["ColCell"])[1]
    ColCell = np.empty((Ncol), dtype=object)
    ColUnits = np.empty((Ncol), dtype=object)
    if np.shape(test["ColCell"])[1] < np.shape(test["ColCell"])[0]:
        # test=test.transpose()
        Ncol = np.shape(test["ColCell"])[0]
        for i, _j in enumerate(test["ColCell"][:, 0]):
            # print(str(test['ColCell'][i][0][0]))
            ColCell[i] = str(test["ColCell"][i][0][0])
        for i, _j in enumerate(test["ColUnits"][0, :]):
            if len(test["ColUnits"][0, i]) > 0:
                ColUnits[i] = str(test["ColUnits"][0, i][0])
            else:
                ColUnits[i] = " "
    else:
        Ncol = np.shape(test["ColCell"])[1]
        for i, _j in enumerate(test["ColCell"][0, :]):
            # print(test['ColCell'][0,i][0])
            ColCell[i] = str(test["ColCell"][0, i][0])
        for i, _j in enumerate(test["ColUnits"][0, :]):
            if len(test["ColUnits"][0, i]) > 0:
                ColUnits[i] = str(test["ColUnits"][0, i][0])
            else:
                ColUnits[i] = " "
    return ColCell, ColUnits


def load_trix_by_ind(
    CatName,
    index,
    SearchParValue=None,
    num=None,
    catalogs_dir="./data",
    Ncol=None,
    Verbose=True,
    store=None,
):  # load_cat in Eran's library
    """Description: given a catalog basename and the index of a trixel, load the content of the corresponding trixel dataset to a numpy array
    Input  :- CatName
            - trixel index, or a a dataset name
            - A two element vector of lower and upper value. Only lines in which the sorted parameter is between the low and high value will be retrieved.
            If empty, retrieve all lines. Default is empty.
            -number of columns in the catalog.
    Output :-a numpy array with the content of the trixel, Ind ?
    example:
    By : Maayane Soumagnac (original Matlab function by Eran Ofek)            August 2018"""

    if num is None:  # Phase 1: per-catalog trixel grouping from the registry
        num = registry.ncat_in_file(CatName)
    if not isinstance(index, str):
        names = get_file_dataset_from_trixel_id(CatName, index, NfilesinHDF=num, Verbose=Verbose)
        Filename = names[0]
        Data_set_name = names[1]
    else:
        # A bare string dataset-name index is not supported (Filename/Data_set_name
        # would be undefined below); pass an integer trixel id. Fail loudly.
        raise ValueError(
            "load_trix_by_ind: a string dataset-name index is not supported; "
            "pass an integer trixel id"
        )
    CatDir = get_CatDir(CatName)

    if store is not None:  # fetch the trixel file on demand
        store.ensure(Filename)

    if SearchParValue is None:
        trixel_data = (
            class_HDF5.HDF5(catalogs_dir + "/" + CatDir + "/" + Filename)
            .load(Data_set_name, numpy_array=True)
            .T
        )
        Ind = 1
    else:
        # load the index file
        VarIndStr = Data_set_name + "_Ind"  # the name of the index file
        if Verbose:
            print("Filename is", Filename)
        DataInd = (
            class_HDF5.HDF5(catalogs_dir + "/" + CatDir + "/" + Filename)
            .load(VarIndStr, numpy_array=True, Verbose=Verbose)
            .T
        )  # the content f the index file
        if len(DataInd) > 0:
            Ndi = np.shape(DataInd)[0]
            I1 = bin_sear(DataInd[:, 1], SearchParValue[0])
            I2 = bin_sear(DataInd[:, 1], SearchParValue[1])
            # print('before the if, I1 is {0} and I2 is {1}'.format(I1,I2))
            Ind = DataInd[I1, 0]  # the
            Offset = np.append(DataInd[I1, 0] - 1, 0)
            if I1 == I2:
                I2 = I2 + 1
            I2 = min(I2, Ndi - 1)
            Block = [1 + DataInd[I2, 0] - DataInd[I1, 0], Ncol]
            # print('Block is',Block)
            trixel_data = (
                class_HDF5.HDF5(catalogs_dir + "/" + CatDir + "/" + Filename)
                .load(Data_set_name, Offset=Offset, Block=Block, numpy_array=True, Verbose=Verbose)
                .T
            )
            # seach the indexes of the
        else:
            trixel_data = np.array([])
            Ind = None
    return trixel_data, Ind


def bin_sear(X, Val):  # Util.find.of eran
    """Description:
    Input  :- sorted vector (ascending)
            - Value to search
    Output :- Index of closest value
    example:
    By : Maayane Soumagnac (original Matlab function by Eran Ofek)            August 2018"""
    N = len(X)
    if N == 1:
        IndVal = 1
    else:
        Ind1 = 0
        Ind2 = N - 1
        IndM = math.floor(0.5 * N)
        Y1 = X[Ind1]
        Y2 = X[Ind2]
        Ym = X[IndM]
        Found = 0
        while Found == 0:
            if Val > Ym:
                Ind1 = IndM
                Y1 = X[Ind1]
                if Ind2 - Ind1 >= 2:
                    IndM = math.floor(0.5 * (Ind2 + Ind1))
                else:
                    Found = 1
                    if abs(Val - Y1) < abs(Val - Y2):
                        IndVal = Ind1
                    else:
                        IndVal = Ind2
                Ym = X[IndM]
            elif Val < Ym:
                Ind2 = IndM
                Y2 = X[Ind2]
                if Ind2 - Ind1 >= 2:
                    IndM = math.floor(0.5 * (Ind1 + Ind2))
                else:
                    Found = 1
                    if abs(Val - Y1) < abs(Val - Y2):
                        IndVal = Ind1
                    else:
                        IndVal = Ind2
                Ym = X[IndM]
            else:
                Found = 1
                IndVal = IndM
        return IndVal


def mfind_bin(X, Vals):
    """Description: Binary search on a vector running simolutnously on
    multiple values. A feature of this program is that it
    you need to add 1 to the index in order to make sure
    the found value is larger than the searched value.
          Input  :- Sorted column vector.
                  - Row vector of values to search.
          Output :- Indices of nearest values.
          example:
          By : Maayane Soumagnac (original Matlab function by Eran Ofek)            August 2018"""
    Nvals = len(Vals)
    N = len(X)
    I1 = np.ones(Nvals)
    I2 = N * np.ones(Nvals)
    Im = np.floor(0.5 * (I1 + I2)).astype(int)
    # print('Im is',Im)
    PrevIm = np.zeros(np.shape(Im)[0]).astype(int)
    # print('PrevIm is', PrevIm)
    # pdb.set_trace()
    if np.shape(X)[0] < 2:
        if X.size == 0:
            Im = []
        else:
            Im = np.ones(Nvals).astype(int)
    else:
        while not np.all(Im == PrevIm):
            # print(np.all(Im==PrevIm))
            # print('X[Im-1] is',X[Im-1])
            FlagU = Vals > X[Im - 1]
            # print('FlagU is',FlagU)
            FlagD = np.invert(FlagU)
            # print('FlagD is',FlagD)
            I1[FlagU] = Im[FlagU]
            I2[FlagD] = Im[FlagD]
            PrevIm = Im
            Im = np.floor(0.5 * (I1 + I2)).astype(int)
            # print('Im is',Im)
            # print('PrevIm is',PrevIm)
    return Im


def get_file_dataset_from_trixel_id(
    CatName, index, NfilesinHDF, Verbose=True
):  # get_file_var_from_htmid in Eran's library
    """Description: given a catalog basename and the index of a trixel and the number of trixels in an HDF5 file,
    create the trixel dataset name
    Input  :- CatName
            - index
            - NfilesinHDF: number of datasets in an HDF5 files (default is 100)
    Output :- Filename: name of the HDF5 file where the trixel_dataset is stored
            - Datasetname: name of the trixel_dataset
    example:
    By : Maayane Soumagnac (original Matlab function by Eran Ofek)            August 2018"""

    if Verbose:
        print("index is", index)
    num_file = math.floor(index / NfilesinHDF) * NfilesinHDF  # equivalent to index//Nfiles*Nfiles
    # Keep printf %d here: it coerces a possibly-float id to an int, whereas an
    # f-string / str.format ':06d' would raise on a float.
    Filename = "%s_htm_%06d.hdf5" % (CatName, num_file)  # noqa: UP031
    DatasetName = "htm_%06d" % index  # noqa: UP031
    return Filename, DatasetName


def Number_of_trixels(Catname, catalogs_dir="./data", CatDir=None):
    """Description: finds the number of trixels for a given catalod
    Input  :- catalog basename
    Output :- number of trixels for this catalog
    example:
    By : Maayane Soumagnac (original Matlab function by Eran Ofek)            August 2018"""

    IndexFileName = get_index_filename(Catname)[0]  # name of the index file associated with Catname
    IndexVarName = get_index_filename(Catname)[
        1
    ]  # name of the data set containing the index filename content
    List_of_dict = load_HTM_ind(
        IndexFileName, IndexVarName, catalogs_dir=catalogs_dir, CatDir=CatDir
    )[0]
    Number_of_trixels_in_cat = len(List_of_dict)
    return Number_of_trixels_in_cat
