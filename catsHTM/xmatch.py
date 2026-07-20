"""catsHTM cross-matching: xmatch_2cats and its helpers.

Extracted from the historical script.py monolith (behaviour unchanged).
"""

import math
import os
import time

import numpy as np
import tqdm

from . import celestial, registry, store
from .reader import (
    Number_of_trixels,
    cone_search,
    get_CatDir,
    get_index_filename,
    load_colcell,
    load_HTM_ind,
    load_trix_by_ind,
    mfind_bin,
    search_sortedlat,
)
from .simplify import simplify3

__all__ = ["xmatch_2cats", "match_cats", "sources_match", "Example_QueryAllFun"]


def sources_match(CatName, Cat, SearchRadius_arcs=2, catalog_dir="./data"):
    """Description: .
    Input  : - Catalog name (e.g., 'GAIADR1').
            -
            -
            -
            - Optionnal:-Radius [arcsec]: default is 2 arcsec
    By : Maayane Soumagnac (original Matlab function by Eran Ofek)            Oct 2020
    Output  :"""

    Rad = 180.0 / math.pi
    SearchRadius_rad = SearchRadius_arcs / (
        Rad * 3600
    )  # converts arcsec radius into radians radius

    Ra = Cat[:, 0]  # in rad!
    Dec = Cat[:, 1]  # in rad!
    MedRa = np.nanmedian(Ra)
    MedDec = np.nanmedian(Dec)
    D = celestial.sphere_dist_fast(MedRa, MedDec, Ra, Dec)[0]
    # print('D is',D)
    Radiusi = np.max(D) * (1 + 10 * np.spacing(1))
    Radius = Radiusi * Rad * 3600  # converts to arcsec
    # print('Radius',Radius)
    # print('MedRa',MedRa)
    # print('MedDec',MedDec)
    CatHunsorted, ColCelH, ColUnitsH = cone_search(
        CatName, MedRa, MedDec, Radius, catalogs_dir=catalog_dir
    )
    # print('CatHunsorted:',CatHunsorted)
    if CatHunsorted.ndim < 2:
        CatH = CatHunsorted
    else:
        CatH = CatHunsorted[np.argsort(CatHunsorted[:, 1])]  # sort by declination
    # print('ColCelH',ColCelH)
    # pdb.set_trace()
    Nsrc = np.shape(Cat)[0]
    CatM = {}
    CatM["Match"] = np.empty((Nsrc, len(ColCelH)))
    Cat = np.empty((Nsrc, len(ColCelH) + 2))
    Cat[:, :] = np.nan
    CatM["Match"][:, :] = np.nan
    CatM["Dist"] = np.empty((Nsrc), dtype=object)
    CatM["Dist"][:] = np.nan
    CatM["Nmatch"] = np.zeros((Nsrc, 1))
    if len(CatH) != 0:
        for Isrc in range(Nsrc):
            # print('I am running sortedlat')
            Ind = search_sortedlat(CatH, Ra[Isrc], Dec[Isrc], SearchRadius_rad).astype(int)
            # print('I am done running sortedlat')
            if len(Ind) != 0:
                # print('Isrc',Isrc)
                # print('Ind',Ind)
                Dist = celestial.sphere_dist_fast(Ra[Isrc], Dec[Isrc], CatH[Ind, 0], CatH[Ind, 1])[
                    0
                ]
                Distmin = Dist
                Nmatch = len(Ind)
                if Nmatch > 1:
                    #    print('there is more than one match')
                    #    print('Dist',Dist)
                    #    print('np.min(Dist)',np.min(Dist))
                    Distmin = np.min(Dist)
                    #    print('type(Dist)',type(Dist))
                    #    print('np.shape(Dist)',np.shape(Dist))
                    #    print('np.argmin(Dist)',np.argmin(Dist))
                    MinInd = np.argmin(Dist)
                    Ind = Ind[MinInd]

                CatM["Match"][Isrc, :] = CatH[Ind, :]
                CatM["Dist"][Isrc] = Distmin
                CatM["Nmatch"][Isrc] = Nmatch
                Cat[Isrc, :-2] = CatH[Ind, :]
                Cat[Isrc, -1] = Distmin
                Cat[Isrc, -2] = Nmatch

    CatM["ColCell"] = ColCelH

    return CatM, Cat


def match_cats(Cat, Refcat, Radius=2, RadiusUnits="arcsec"):
    """Description: translation of VO.search.match_cats of Eran. Given two spherical coordinate catalogs. - for each entry
                  in the reference catalog (second input argument), search for all nearby sources in the catalog (first input).
                       Input  :- A catalog sorted by declination. Ra and Dec in Rad
                               - A reference catalog. Ra and Dec in rad
                               - 'Radius' - Search radius. This is either a scalar or a vector which length is identical to that of the reference
                     catalog (second input). If a vector than each source in the reference catalog may have a different search radius.
                     Default is 2 (arcsec).
                               - 'RadiusUnits' - Search radius units. See convert.angular for options. Default is 'arcsec'.
                       Output :-Vec: a dictionnary with the following keys
                        Vec['Nfound']= A vector, the size of RefCat, with the number of sources found in the catalog Cat that are within the search radius from the source with same indice in refcat. in the reference catalog.
                        Vec['MinDist']=A vector, the size of RefCat, with the minimum distance (radians) of matched sources in Cat to the source of same indice in RefCat. NaN if not found.
                             - Res: a list of dictionnaries (one item per *matched* refernce source! this list is not the size of cat1, it is the size of the
                             number of objects in cat1 that DO have at least one cross-matched object in cat2):
                                Res['IndRef']=Index of source in reference catalog.
                                Res['IndCat']=List of indices in the catalog that are matched to
    %                       the 'IndRef' source of the reference catalog.
                                Res['Dist']= Vecor of angular distances (radians) for each one
    %                       of the sources indicated in 'IndCat'.
                                Res['Num']=Number of sources within search radius
                                - IndCatMinDist: vector, the size of Refcat, with the indice of the cat2 nearest sources to the cat1 source of indice Res[Indref]. NaN if no source was found
                       example:
                       By : Maayane Soumagnac (original Matlab function by Eran Ofek)            August 2018"""
    # print('I am running matchcats')
    if RadiusUnits == "rad":
        Radius = Radius
    if RadiusUnits == "arcsec":
        Radius = math.pi * Radius / (180.0 * 3600.0)

    Ncat = np.shape(Cat)[0]
    # print('Ncat is',Ncat)#ok
    # print('Refcat is',Refcat)
    Nref = np.shape(Refcat)[0]
    # print('Nref is', Nref)#ok
    Radius = Radius * np.ones(Nref)
    Res = []
    Iuppx = mfind_bin(Cat[:, 1], Refcat[:, 1] + Radius)  # only if second column is dec!
    Ilowx = mfind_bin(Cat[:, 1], Refcat[:, 1] - Radius)  # only if second column is dec!
    # print('Iupx is',Iuppx)#ok
    # print('Ilowx is',Ilowx)#ok
    Ilow = np.zeros(np.shape(Ilowx)[0])
    for r, _s in enumerate(Ilowx):
        Ilow[r] = max(1, Ilowx[r])
    # Ilow=np.max(1,Ilowx)

    Iupp = np.zeros(np.shape(Iuppx)[0])
    for r, _s in enumerate(Iuppx):
        Iupp[r] = min(Ncat, Iuppx[r] + 1)
    # print('Iup is',Iupp)#ok
    # print('Ilow is',Ilow)#ok
    Ncand = Iupp - Ilow
    Ic = np.array(np.where(Ncand >= 1))[0]
    # print('Ic is',Ic)
    # print(np.shape(Ic))
    # print('Ic is',Ic)#index where condition verified, same as matlab one -1
    Nc = np.shape(Ic)[0]
    # print('Nc is',Nc)
    # pdb.set_trace()

    Vec = dict()
    Vec["Nfound"] = np.zeros(Nref)
    # vectornan=np.empty(Nref)
    # vectornan[:]=np.nan
    Vec["MinDist"] = np.full(Nref, np.nan)  # vectornan
    Vec["MinPa"] = np.full(Nref, np.nan)  # vectornan
    K = 0
    IndCatMinDist = np.full(Nref, np.nan)  # vectornan

    for Icr in range(Nc):
        # print("Vec['MinDist']5 is", Vec['MinDist'])
        # print('Nc is',Nc)
        Iref = Ic[Icr]
        # print('Iref is',Iref)#ok
        # pdb.set_trace()
        # print('Iref, type:{0},{1}'.format(Iref,type(Iref)))
        # print('Ilow[Iref], type:{0},{1}'.format(Ilow[Iref], type(Ilow[Iref])))
        # print('Iup[Iref], type:{0},{1}'.format(Iupp[Iref], type(Iupp[Iref])))
        # print('Iupp[Iref]-Ilow[Iref]+1, type:{0},{1}'.format(Iupp[Iref]-Ilow[Iref]+1, type(Iupp[Iref]-Ilow[Iref]+1)))
        # print(Ilow[Iref].is_integer())
        if (not Ilow[Iref].is_integer()) | (not Iupp[Iref].is_integer()):
            raise Exception("Ilow[Iref] and Iupp[Iref] should be integers")
        Icat = np.linspace(
            int(Ilow[Iref]), int(Iupp[Iref]), int(Iupp[Iref] - Ilow[Iref] + 1)
        ).astype(int)
        # print('Icat is',Icat)#ok
        # print('Cat[Icat-1,0] is',Cat[Icat-1,0])#ok
        # print('Cat[Icat-1,1] is',Cat[Icat-1,1])#ok
        # print('Refcat[Iref,0]',Refcat[Iref,0])#ok
        # print( 'Refcat[Iref,1]) is',Refcat[Iref,1])#ok
        Dist = celestial.sphere_dist_fast(
            Cat[Icat - 1, 0], Cat[Icat - 1, 1], Refcat[Iref, 0], Refcat[Iref, 1]
        )[0]
        # print('In matchcats, Dist is',Dist)
        # print('Radius[Iref] is',Radius[Iref])
        IndRelative = np.where(Dist <= Radius[Iref])[0]
        IndCat = Ilow[Icr] - 1 + IndRelative
        # print('IndRelative is',IndRelative)#ok
        # print('IndCat is',IndCat)#ok
        Vec["Nfound"][Iref] = np.shape(IndCat)[0]  # ok
        # print("Vec['Nfound'][Iref] is",Vec['Nfound'][Iref])#ok
        # pdb.set_trace()
        if Vec["Nfound"][Iref] > 0:
            Vec["MinDist"][Iref] = np.min(Dist[IndRelative])
            MinInd = np.argmin(Dist[IndRelative])
            Resi = dict()
            K = K + 1
            Resi["IndCat"] = IndCat
            Resi["IndRef"] = Iref
            Resi["Num"] = np.shape(IndCat)[0]
            Resi["Dist"] = Dist[IndRelative]
            # print("Resi['Dist']",Resi['Dist'])
            Res.append(Resi)
            # print("Vec['MinDist'] 1.5 is", Vec['MinDist'])
            IndCatMinDist[Iref] = IndCat[MinInd]
            ##print('IndCatMinDist[Iref] is {0} and p.min(Dist[IndRelative]) is {1}'.format(IndCatMinDist[Iref],np.min(Dist[IndRelative])) )
        # #print("Vec['MinDist'] 1.8 is", Vec['MinDist'])# ca met IndCatMinDist[Iref] dans Vec['MinDist'][Iref]
        # print("Vec['MinDist'] 2 is", Vec['MinDist'])
        # print("Vec['MinDist'] 3 is", Vec['MinDist'])
        # pdb.set_trace()
    # print("Vec['MinDist'] 4 is", Vec['MinDist'])
    # pdb.set_trace()
    # print('In matchcat, Ind is',Res)
    return Vec, Res, IndCatMinDist  # Match,Ind,IndCatMinDist


def Save_cross_matched_catalogs(Cat1, Cat2Matched, output_dir=None):
    """Description: save the outputs of xmatch_2cats, in a directory with
    Input  :- Catalog 1 basename
            - Catalog 2 basename
            -Search_radius: default is 2
            -Search_radius_units: default is arcsec
            -QueryFun: function to be applied to the catalog
            -QUeryFunPar: parameters for QueryFun
    Output :
    example:
    By : Maayane Soumagnac (original Matlab function by Eran Ofek)            August 2018
    """


def Example_QueryAllFun(Cat1, Ind, Cat2, IndCatMinDist, i, additionnal_args=None):
    print("****** I am running Example_QueryAllFun *******")
    print("Cat1, the content of the catalog_1's trixel is", Cat1)
    print("Cat2, the content of a catalog_2' trixel overlapping with Cat1 is", Cat2)
    print(
        "Ind is a list of dictionnaries, with one dictionnary per Cat1's object having one or more counterparts in Cat2; "
    )
    print("""Ind[i]["IndRef"]=Index of the Cat1's source having one or more counterpart in Cat2""")
    print("""Ind[i]["IndCat"]=List of indixes of the Cat2's counterparts.""")
    print(
        """Ind[i]["Dist"]= Vecor of angular distances (radians) between the Cat1's source and its counterparts in Cat2"""
    )
    print("Ind:", Ind)
    print(
        "IndCatMinDist is a vector, with as many elements as lines in Cat1, with 'nan' at lines where there is no counterpart in Cat2, and at line where there is, the catalog_2's index of the closest counterpart"
    )
    print("IndCatMinDist:", IndCatMinDist)
    if additionnal_args is not None:
        np.savetxt(additionnal_args[0] + "/Cat1_" + str(i) + ".txt", Cat1)
    else:
        np.savetxt("./Cat1_" + str(i) + ".txt", Cat1)
    print("***********************************************")
    print('press "c" to continue, "q" to quit')
    # pdb.set_trace()  # debug leftover, neutralized in Phase 0
    return Cat1


def xmatch_2cats(
    Catname1,
    Catname2,
    Search_radius=2,
    QueryAllFun=None,
    QueryAllFunPar=None,
    catalogs_dir="./data",
    Verbose=False,
    save_results=False,
    save_in_one_file=True,
    save_in_separate_files=True,
    output="./cross-matching_results",
    time_it=True,
    Debug=False,
    fetch=False,
    mirror_root=None,
    verify_tls=False,
):
    """Description: cross match two HDF5/HTM catalogs: for each source in the first catalog, the index of the nearest source in the second catalog
    (nearest within some specified distance) is saved.
            Input  :- Catalog 1 basename
                    - Catalog 2 basename
                    -Search_radius: default is 2 (in arcsec)
                    -QueryFun: function to be applied to the catalog
                    -QUeryFunPar: parameters for QueryFun
                    -Verbose: set to True if yu want the code to tell you what it is doing at each step and output intermediate outputs
                    -save_results: if True the the cross-matching pieces of catalog_1 and catalog_2 will be saved. Beware: only on object of catalog 2 (the closest)
                    is saved per object of catalog 1 having a counterpart.
                    -save_in_one_file: if True the results will be saved in one file, of which the first columns are of catalog1 (only those for which
                    cross matching entries in catalog_2 were found), and then come the columns of catalog2
                    -save_in_two_files: if True the results will be saved in two separate files. One has the entries of catalog_1 having at least one counterpart in catalog2
                    and the second is the entries of catalog 2 for the closest counterparts of catalog_2
                    -catalogs_dir: the directory where the HDF5 catalogs are stored
            Output : if save_results=True, the cross-matching pieces of catalog_1 and catalog_2 are stored in the output directory given as the "output" key.
            example: catsHTM.xmatch_2cats('FIRST','NVSS',Verbose=False,save_in_one_file=True,save_results=True,save_in_separate_files=True)
            By : Maayane Soumagnac (original Matlab function by Eran Ofek)            August 2018
    """

    # Converts search_radius into radians

    Rad = 180.0 / math.pi
    Search_radius = Search_radius / (Rad * 3600)  # converts arcsec radius into radians radius

    ###### find the max level between the level of each catalog #####

    CatDir1 = get_CatDir(Catname1)  # le catalog 1 sous forme de numpy array
    CatDir2 = get_CatDir(Catname2)  # le catalog 1 sous forme de numpy array
    ##if Verbose==True:

    # Phase 2: optional on-demand fetch of both catalogs' index, .mat and trixel
    # files from the mirror into catalogs_dir. Off by default (local files only).
    store1 = store2 = None
    if fetch:
        _mirror = store.DEFAULT_MIRROR_ROOT if mirror_root is None else mirror_root
        store1 = store.TrixelStore.from_catalog(
            registry.get(Catname1), catalogs_dir, _mirror, verify_tls=verify_tls
        )
        store2 = store.TrixelStore.from_catalog(
            registry.get(Catname2), catalogs_dir, _mirror, verify_tls=verify_tls
        )

    IndexFileName1 = get_index_filename(Catname1)[
        0
    ]  # name of the index file associated with Catname
    IndexVarName1 = get_index_filename(Catname1)[
        1
    ]  # name of the data set containing the index filename content
    if store1 is not None:
        store1.ensure(IndexFileName1)
    HTM1 = load_HTM_ind(IndexFileName1, IndexVarName1, catalogs_dir=catalogs_dir, CatDir=CatDir1)[
        0
    ]  # content of the catalog index file into a dictionnary

    IndexFileName2 = get_index_filename(Catname2)[
        0
    ]  # name of the index file associated with Catname
    IndexVarName2 = get_index_filename(Catname2)[
        1
    ]  # name of the data set containing the index filename content
    if store2 is not None:
        store2.ensure(IndexFileName2)
    HTM2 = load_HTM_ind(IndexFileName2, IndexVarName2, catalogs_dir=catalogs_dir, CatDir=CatDir2)[0]

    N_trixels_1 = Number_of_trixels(
        Catname1, catalogs_dir=catalogs_dir, CatDir=CatDir1
    )  # number of trixels in catalog 1
    N_trixels_2 = Number_of_trixels(
        Catname2, catalogs_dir=catalogs_dir, CatDir=CatDir2
    )  # number of trixels in catalog 2
    # if Verbose==True:
    print(f"Catalog_1 is {Catname1} ({N_trixels_1} trixels)")
    print(f"Catalog_2 is {Catname2} ({N_trixels_2} trixels)")

    # print('Catalog_2 is', CatDir2)
    # print('The number of trixels in {0} is {1}'.format(CatDir1,N_trixels_1))
    # print('The number of trixels in {0} is {1}'.format(CatDir2,N_trixels_2))

    L1 = celestial.number_of_trixels_to_level(N_trixels_1)[0]  # number of levels in catalog 1
    L2 = celestial.number_of_trixels_to_level(N_trixels_2)[0]  # number of levels in catalog 2

    if Verbose:
        print(f"The level of {Catname1} is {L1}")
        print(f"The level of {Catname2} is {L2}")

    Lmax = max(L1, L2)
    if Verbose:
        print("Lmax is", Lmax)  # ok compared with Eran; maximum level between cat1 and cat2

    ####### Create the list of trixel's indexes associated with each level #########
    print("************** I am building all the trixels relevant to our search **************")

    built_array = celestial.htm_build(Lmax, Verbose=Verbose)
    HTM = built_array[0]
    Level = built_array[
        1
    ]  # une liste de Lmax dictionnaires, tels que dic['level']=un nombre designant le level (0 pour le level1) et dic['ptr']=un np array des indices des rixels a ce level
    # print(HTM[0].coo())
    # pdb.set_trace()
    # print('HTM[0] is',HTM[0])#ok compared with eran
    # print('HTM[1] is', HTM[1])#ok compared with Eran
    # print('HTM[0][coo] is',HTM[0]['coo'])#ok w Eran
    # print('HTM[8][coo] is', HTM[8]['coo'])# ok
    # print('HTM[9][coo] is', HTM[9]['coo'])#ok
    # print('HTM[10920][coo] is',HTM[10920]['coo'])#ok

    # ('HTM[10920] is',HTM[10920])
    # pdb.set_trace()

    Level1 = Level[
        L1 - 1
    ]  # le dictionnaire de Level correspondant au level L1: Level1['Level']=L1-1 et Level1['ptr']= le unumpy array des index des trixesls a ce niveau
    Level2 = Level[L2 - 1]
    if Verbose:
        print("Level1:", Level1)
        print("Level2:", Level2)

    Nh1 = len(Level1["ptr"])  # the number of trixels in the highest level
    print(f"The number of trixels in the highest level, for {Catname1} is {Nh1}")  # ok
    # pdb.set_trace()
    Nh2 = len(Level2["ptr"])
    print(f"The number of trixels in the highest level, for {Catname2} is {Nh2}")  # ok
    # pdb.set_trace()

    if store2 is not None:
        store2.ensure(
            Catname2 + "_htmColCell.mat", required=False
        )  # xmatch builds headers from the .mat
    ColCell2 = load_colcell(catalogs_dir + "/" + CatDir2, Catname2)[0]
    ColUnits2 = load_colcell(catalogs_dir + "/" + CatDir2, Catname2)[1]
    Ncol2 = np.shape(ColCell2)[0]

    if store1 is not None:
        store1.ensure(Catname1 + "_htmColCell.mat", required=False)
    ColCell1 = load_colcell(catalogs_dir + "/" + CatDir1, Catname1)[0]
    ColUnits1 = load_colcell(catalogs_dir + "/" + CatDir1, Catname1)[1]
    np.shape(ColCell1)[0]
    if Verbose:
        print(f"{CatDir1} has the following fields {ColCell1}")
        print("in units", ColUnits1)
        print(f"{CatDir2} has the following fields {ColCell2}")
        print("in units", ColUnits2)
    # At this stage, we have 2 Level dictionnaries, one per each catalog, such that LevelX['level'] is the number of the highest level (0 for level 1)
    # and LevelX['ptr'] is the list of trixels indexes at the highest level
    # Next, we go through all the highest level trixels of Catalog 1, and for each trixel, if it contains sources, we check if there are some overlapping trixels in catalog 2

    if save_results:
        if os.path.exists(output):
            print("the output directory, " + output + " exists already")
        else:
            os.mkdir(output)
    header1 = ",".join(
        [
            Catname1 + ":" + ColCell1[i] + " (" + ColUnits1[i] + ")"
            for i in range(np.shape(ColCell1)[0])
        ]
    )
    header2 = ",".join(
        [
            Catname2 + ":" + ColCell2[i] + " (" + ColUnits2[i] + ")"
            for i in range(np.shape(ColCell2)[0])
        ]
    )
    np.empty((1, np.shape(ColCell1)[0] + np.shape(ColCell2)[0]))
    # print(np.shape(cross_matching_result))
    # print('header1 is',header1)
    # print('header2 is', header2)
    # print(header1+','+header2)
    if save_results:
        if save_in_one_file:
            if os.path.exists(output + "/cross-matching_result_full.txt"):
                print("the txt file exists already, I am removing it")
                os.remove(output + "/cross-matching_result_full.txt")
        if save_in_separate_files:
            if os.path.exists(output + f"/cross-matching_result_{Catname1}.txt"):
                print(f"the txt file for {Catname1} exists already, I am removing it")
                os.remove(output + f"/cross-matching_result_{Catname1}.txt")
            if os.path.exists(output + f"/cross-matching_result_{Catname2}.txt"):
                print(f"the txt file for {Catname2} exists already, I am removing it")
                os.remove(output + f"/cross-matching_result_{Catname2}.txt")

    # print("Level1['ptr'] is", Level1['ptr'])
    # np.savetxt('indexes.txt',Level1['ptr'])
    print("************** I am looking for overlapping trixels **************")
    start = time.time()
    if Debug:
        print(
            "I will stop at the following indexes, if the trixels exists, to debug, ok? press c to continue",
            [
                Nh1 // 1000,
                Nh1 // 200,
                Nh1 // 100,
                Nh1 // 10,
                Nh1 // 4,
                Nh1 // 3,
                Nh1 // 2,
                Nh1 // 1.5,
            ],
        )
        # pdb.set_trace()  # debug leftover, neutralized in Phase 0
    for i in tqdm.tqdm(range(Nh1)):  # for each trixels in the highest level of Cat1
        # print("Level1['ptr'][Nh1-1] is",Level1['ptr'][Nh1-1])
        # print("Level1['ptr'][i] is",Level1['ptr'][i])

        index_cat1 = Level1["ptr"][
            i
        ]  # takes the index of this trixel and check if this trixel contains sources:
        # print('I am looking for Catalog_2 ({0}) trixels overlapping with the trixel #{2} of Catalog_1 ({1})'.format(Catname2,Catname1,index_cat1))
        if HTM1[index_cat1 - 1]["Nsrc"] > 0:  # if the trixel contains sources:
            # if index_cat1==27305:
            if Verbose:
                print(
                    f"I am looking for Catalog_2 ({Catname2}) trixels overlapping with the non-empty trixel #{index_cat1} ({i}/{Nh1}) of Catalog_1 ({Catname1})"
                )
                print("there are {} sources in this trixel".format(HTM1[index_cat1 - 1]["Nsrc"]))
            # print('not empty')
            # print('I am looking for Catalog_2 ({0}) trixels overlapping with the trixel #{2} of Catalog_1 ({1})'.format(Catname2,Catname1,index_cat1))
            # print('the file with index {0} has {1} sources'.format(index_cat1,HTM1[index_cat1]['Nsrc']))
            # start = time.time()
            Cat1 = load_trix_by_ind(
                Catname1,
                index_cat1,
                num=100,
                catalogs_dir=catalogs_dir,
                Verbose=Verbose,
                store=store1,
            )[0]  # load the content of that trixel (in the form of a numpy array)
            # ongoing1=time.time()
            # print(Cat1)#ok
            # Cat 1 is a numpy array with the content of a trixel that contains sources, at the highest level of Catalog1
            # PolesCoo ok
            # print("HTM[index_cat1-1]['coo'] is",HTM[index_cat1-1]['coo'])#ok

            MeanRa = np.mean(HTM[index_cat1 - 1]["coo"][:, 0])  # le meam Ra de ce trixel
            MeanDec = np.mean(HTM[index_cat1 - 1]["coo"][:, 1])  # le mean Dec de ce trixel

            MinDec = np.min(HTM[index_cat1 - 1]["coo"][:, 1]) - Search_radius
            MaxDec = np.max(HTM[index_cat1 - 1]["coo"][:, 1]) + Search_radius
            # print('MeanRa is', MeanRa) #ok
            # print('MeanDec is',MeanDec)#ok

            D = celestial.sphere_dist_fast(
                MeanRa, MeanDec, HTM[index_cat1 - 1]["coo"][:, 0], HTM[index_cat1 - 1]["coo"][:, 1]
            )[0]
            # print('D is',D)
            CircRadius = np.max(D) + Search_radius
            # print('CircRadius is',CircRadius)
            ID2 = celestial.htm_search_cone(HTM2, MeanRa, MeanDec, CircRadius, Ind=[])
            # if Verbose==True:
            ID2w = simplify3(ID2)
            time.time()
            if Verbose:
                print(f"there are {len(ID2w)} trixel overlapping with it")  # ok
                # pdb.set_trace()
                print(
                    f"the list of trixels indexes of Catalog_2({Catname2}) overlapping with the trixel #{index_cat1} of Catalog_1({Catname1}) is {ID2w}"
                )
            # print('the list without brakets is',ID2w)# a list of indexes of cat2 trixels, which overlap with the cat1 trixel

            # load all the data corresponding to ID2w
            Nid2 = len(
                ID2w
            )  # the number of trixels of cat 2 overlapping with the given trixel of cat1 which we are examining.

            for s in range(
                Nid2
            ):  # for all trixels of catalog 2 overlapping with the given trixel of catalog1
                if s == 0:
                    [Cat2, Ind2] = load_trix_by_ind(
                        Catname2,
                        ID2w[s],
                        [MinDec, MaxDec],
                        catalogs_dir=catalogs_dir,
                        Ncol=Ncol2,
                        Verbose=Verbose,
                        store=store2,
                    )
                    np.shape(Cat2)[0]
                    # Cat2ID=np.array(list(zip(ID2w[i]*np.ones(N2),Ind2+np.array(range(N2)))))#MAYBE Ind2-1?
                    # print('len(Cat2) after i=0 is',len(Cat2))
                    # pdb.set_trace()
                else:
                    if Verbose:
                        print("**********")
                        print(
                            f"(catalog_2) {Catname2}'s trixel (overlapping with (catalog_1) {Catname1}'s trixel) of index {index_cat1}:"
                        )
                    [Cat2tmp, Ind2] = load_trix_by_ind(
                        Catname2,
                        ID2w[s],
                        [MinDec, MaxDec],
                        catalogs_dir=catalogs_dir,
                        Ncol=Ncol2,
                        Verbose=Verbose,
                        store=store2,
                    )
                    # print('i={0},shape(Cat2) and shape(Cat2tmp) are {1} and {2}'.format(i,np.shape(Cat2),np.shape(Cat2tmp)))
                    # pdb.set_trace()
                    # ongoing3 = time.time()
                    if len(Cat2) > 0:
                        # print('at this (1) stage len(Cat2) is',len(Cat2))
                        # print('Cat2tmp (1) is',Cat2tmp)
                        if len(Cat2tmp) > 0:
                            Cat2 = np.vstack((Cat2, Cat2tmp))
                            np.shape(Cat2)[0]
                        # else:

                        # Cat2ID=np.vstack((Cat2ID,np.array(list(zip(ID2w[i]*np.ones(N2),Ind2+np.array(range(N2)))))))#MAYBE Ind2-1?
                        # else: Cat2 reste tel quel
                    else:  # si Cat2 etait vide
                        # print('at this (2) stage len(Cat2) is',len(Cat2))
                        # print('Cat2 was empty?')
                        if len(Cat2tmp) > 0:  # si Cat2tmp n'est pas vide, Cat2 devient lui
                            # print('Cat2tnp.argwhere(np.isnan(x))mp (2) is',Cat2tmp)
                            Cat2 = np.copy(Cat2tmp)
                            np.shape(Cat2)[0]
                # print('Cat 2 is', Cat2)
                # pdb.set_trace()
                # Cat2ID=np.vstack((Cat2ID,np.array(list(zip(ID2w[i]*np.ones(N2),Ind2+np.array(range(N2)))))))#MAYBE Ind2-1?
                # else: Cat2 reste vide
            # print('Cat2 is',Cat2)
            # print('len(Cat2) is',len(Cat2))
            # print('np.shape(Cat1) is',np.shape(Cat1))
            # print('np.shape(Cat2) is', np.shape(Cat2))
            # ongoing4 = time.time()
            # C'est quoi Cat2? Cat2 is a catalog with the content of *all the Catalogue 2 trixels overlapping with the given trixel of cat1
            # C'est quoi Cat2ID?*

            # print('Cat2 before sorting is',Cat2)
            # print('Cat2[:, 1] is',Cat2[:,1] )
            # pdb.set_trace()
            # print('len(Cat2) after the loop is',len(Cat2))
            # pdb.set_trace()
            if len(Cat2) > 0:
                cat2 = Cat2[
                    Cat2[:, 1].argsort(),
                ]  # cat2 est Cat2 -l'ensemble des trixels qui overlappent cat1 -trié par Dec croissant. On a besoin de ca pour applyer match_cats.
                # np.savetxt('cat2.txt', cat2)
                # SI=Cat2[:, 1].argsort() #SI est les indexes de Dec croissants de Cat2
                # print('SI is',SI)# ok, verifie avec matlab
                # probleme: cat 2 c est toutes les sources des overlapping trixels. Nous on veut que les sources reelelemt overlapping. donc on run match_cat
                # ongoing5 = time.time()
                [Match, Ind, IndCatMinDist] = match_cats(
                    cat2, Cat1, Radius=Search_radius, RadiusUnits="rad"
                )
                # print('Ind',Ind)
                # pdb.set_trace()

                if QueryAllFun is not None:
                    if Verbose:
                        print("I am applying a function on the cross-match result!")
                    # if i==0:
                    #    Data=np.array([])
                    # else:
                    # call for its side effects; the return value is unused here
                    QueryAllFun(Cat1, Ind, cat2, IndCatMinDist, i, additionnal_args=QueryAllFunPar)
                    # CAREFULLLLLLL it s cat2 not Cat2!!!!
                    # print(Data)
                    # pdb.set_trace()

                # ongoing6 = time.time()

                # Match:a dictionnary with the following keys
                # Match['Nfound']= a vector, the length of cat1, with the number of sources found in the cat2 that are within the search radius from the source in the reference catalog Cat1.
                # Match['MinDist']=a vector, the size of cat1, wiht the Minimum distance (radians) of sources in cat2 to the source in cat1. NaN if not found
                # Ind: a list of dictionnaries (as many as sources in Cat1 THAT HAVE CROSS-MTACHED SOURCES in cat2)
                # Ind[i]['IndRef']=Indice of source in cat1
                # Ind[i]['IndCat']=List of indices in cat2 that are matched to the 'IndRef' source of Cat1.
                # Ind[i]['Dist']= Vecor of angular distances (radians) for each one of the sources indicated in 'IndCat'.
                # Ind[i]['Num']=Number of sources within search radius
                # IndCatMinDist:  a vector of indices of cat2 objects which are the closest to the source in cat1. NaN if not found ??

                # print("Match['Nfound'] is",Match['Nfound']) #ok, verifie avec matlab
                # print("Match['MinDist'] is", Match['MinDist'])  #ok, verifie avec matlab
                # print("Match['MinPA'] is", Match['MinPa']) #ok, verifie avec matlab
                # print("Ind is",Ind)
                # print("the Ind['Num'] are:",[Ind[i]['Num'] for i in range(len(Ind))]) # ok
                # print("the Ind['IndCat'] are:", [Ind[i]['IndCat'] for i in range(len(Ind))])  # ok, moi=matlab-1, normal
                # print("the Ind['IndRef'] are:", [Ind[i]['IndRef'] for i in range(len(Ind))])  # ok, moi=matlab-1, normal
                # print("the Ind['Dist'] are:", [Ind[i]['Dist'] for i in range(len(Ind))]) # ok
                # pdb.set_trace()
                # print('IndCatMinDist is',IndCatMinDist)#ok, moi=matlab-1, normal
                # print('the shape of IndCatMinDist is',np.shape(IndCatMinDist)[0]) #ok
                """ if (~isempty(InPar.QueryAllFun))
                                % execute InPar.QueryAllFun
                                %  QueryAllFun(Cat1,Ind,Cat2,varargin)
                                if (Ih1==Istart)
                                    Data = [];
                                end

                                Data = InPar.QueryAllFun(Cat1,Ind,Cat2,IndCatMinDist,InPar.QueryAllFunPar{:},'Data',Data,'Ih1',Ih1,'Nh1',Nh1,'SearchRadius',InPar.SearchRadius);
                            end"""
                IsN = np.isnan(
                    IndCatMinDist
                )  # un tableau de booleans qui est True la ou il y a zero sources cross-matched, et False la ou il y en a
                # print('IsN is',IsN)
                # print('IsN is',IsN) ok, mais moi c est des True et False et matlab c est des 0 et 1
                # print('the shape of IsN is',np.shape(IsN)) ok
                IndCatMinDist[IsN] = True  #
                # if V
                # print('IndCatMinDist is now',IndCatMinDist) # un tableau de la taille de cat1 avec : la ou il y a pas de cross-matched dans cat2: 1, et la ou il y en a: l'indice de l'objet de cat2 le plus proche
                """
                    ceci: pas clair a quoi ca sert dans le code de matlab. Je laisse tomber.
                    print("Cat2ID is",Cat2ID) #ok mais pas sur qu'il dooivent etre identiques
                    print("SI[IndCatMinDist.astype(int)] is",SI[IndCatMinDist.astype(int)]) #pas ok
                    pdb.set_trace()
                    DataInd=Cat2ID[SI[IndCatMinDist.astype(int)],:]
                    DataInd[IsN,:]=np.nan
                    print('DataInd is', DataInd)  # pareil que matlab mais pas sur que c est bien
                    """
                # print("IndCatMinDist.astype(int) is",IndCatMinDist.astype(int))
                # print("np.shape(cat2)",np.shape(cat2))
                # print("np.shape(IndCatMinDist)",np.shape(IndCatMinDist))
                # print("np.shape(IndCatMinDist.astype(int))",np.shape(IndCatMinDist.astype(int)))

                # print("cat2[IndCatMinDist.astype(int)-1,:] is",cat2[IndCatMinDist.astype(int)-1,:])
                # print('IndCatMinDist.astype(int)-1 is',IndCatMinDist.astype(int)-1)
                # print("cat2[IndCatMinDist.astype(int),:] is", cat2[IndCatMinDist.astype(int), :])
                # print('IndCatMinDist.astype(int) is', IndCatMinDist.astype(int))
                indexes_analog_to_matlab = np.zeros(np.shape(IndCatMinDist))
                indexes_analog_to_matlab[IndCatMinDist != 1] = IndCatMinDist[IndCatMinDist != 1]
                # THIS CHECK IS CRUCIAL! DON'T ARAISE
                # if Verbose==True:
                #    print('i (or matlab Ih1-1)={0},indexes_analog_to_matlab must be matlab Indcatmindist-1 everywhere, check if this is the case: {1}'.format(i,indexes_analog_to_matlab))#ok
                #
                Cat2matched = cat2[indexes_analog_to_matlab.astype(int), :]  # ok
                # Cat2matched=cat2[IndCatMinDist.astype(int),:]
                # Cat2matched=cat2[IndCatMinDist.astype(int),:]
                # print('cat2 is,',cat2)
                # Cat2matched est un tableau, de la longueur de cat1 avec:
                #  -la ligne 0 de cat2 si la ligne correspond a un indice de cat1 qui a pas de cross-match
                #  -s'il y a un cross-matched dans cat2: la ligne de cat2
                # print("np.shape(Cat2matched)",np.shape(Cat2matched))
                # print("np.shape(IsN)",np.shape(IsN))
                Cat2matched[IsN, :] = np.nan  #
                # print('Cat2matched is', Cat2matched)
                if Debug:
                    if i in [
                        Nh1 // 1000,
                        Nh1 // 200,
                        Nh1 // 100,
                        Nh1 // 10,
                        Nh1 // 4,
                        Nh1 // 3,
                        Nh1 // 2,
                        Nh1 // 1.5,
                    ]:
                        print(f"******** i={i} ********")
                        print("I am saving Cat2matched")
                        np.savetxt(output + f"Cat2matched_{i}_4debug.txt", Cat2matched)  # pas ok
                        # pdb.set_trace()  # debug leftover, neutralized in Phase 0
                # print('Cat2matched at the index of IndCatMinDist is',Cat2matched[IndCatMinDist!=1])
                # print('IndCatMinDist', IndCatMinDist)
                # pdb.set_trace()

                # print('Cat2matched is', Cat2matched)
                # un tableau, avec le meme nombre de lignes que cat1 et le nombre de colomnes de cat2 avec:
                #  -NaN si cette ligne de cat1 a pas de cross-match
                #  -s'il y a un cross-matched dans cat2: la ligne de cat2 correspondant a l objet le plus proche
                # print("np.shape(Cat2matched)",np.shape(Cat2matched))

                # print('cat1',cat1)
                # print('Cat2matched is',Cat2matched)#ok avec matlab
                # pdb.set_trace()
                # print('np.shape(Cat2matched is)',np.shape(Cat2matched)) #ok avec matlab

                # from here it is added by me
                # create a numpy array with: columns of cat1, columns of Cat2matched
                # print('let us just make sure that Cat1 and Cat2matched have same number of lines.')ok
                # print('np.shape(Cat1) is',np.shape(Cat1))
                # print('np.shape(Cat2matched) is', np.shape(Cat2matched))

                # if save_results==True:
                #    if os.path.exists(output):
                #        print('the output directory, ' + output+ ' exists already')
                #    else:
                #        os.mkdir(output)
                #    if os.path.exists(output+'/trixel_'+str(index_cat1)+'_'+Catname1):
                #        print('the output directory, ' + output+'/trixel_'+str(index_cat1)+'_'+Catname1 + ' exists already')
                #    else:
                #        os.mkdir(output+'/trixel_'+str(index_cat1)+'_'+Catname1)
                if save_results:
                    cross_matching_result_w_nans = np.hstack((Cat1, Cat2matched))
                    # cross_matching_result_intermediate = np.empty((1,np.shape(Cat1)[1]+np.shape(cat2)[1]))
                    cross_matching_result_intermediate = np.zeros(
                        (1, np.shape(Cat1)[1] + np.shape(cat2)[1])
                    )
                    for i, _j in enumerate(
                        cross_matching_result_w_nans[:, 0]
                    ):  # for all lines,remove the lines where no cross-matched object
                        if not np.all(
                            np.isnan(cross_matching_result_w_nans[i, np.shape(Cat1)[1] :])
                        ):
                            if Verbose:
                                print(
                                    f"At line {i} of Cat1, there is a cross-matched object in cat2"
                                )
                                # print('Cat2matched[i,:] is',Cat2matched[i,:])
                                # pdb.set_trace()
                            if np.shape(cross_matching_result_intermediate)[0] < 2:
                                # print('np.shape(cross_matching_result_intermediate)[0] is',np.shape(cross_matching_result_intermediate)[0])
                                cross_matching_result_intermediate = cross_matching_result_w_nans[
                                    i, :
                                ]
                                cross_matching_result_intermediate_cat1 = (
                                    cross_matching_result_w_nans[i, : np.shape(Cat1)[1]]
                                )
                                cross_matching_result_intermediate_cat2 = (
                                    cross_matching_result_w_nans[
                                        i,
                                        np.shape(Cat1)[1] : np.shape(Cat1)[1]
                                        + np.shape(Cat2matched)[1],
                                    ]
                                )
                            else:
                                # print('else')
                                cross_matching_result_intermediate = np.vstack(
                                    (
                                        cross_matching_result_intermediate,
                                        cross_matching_result_w_nans[i, :],
                                    )
                                )
                                cross_matching_result_intermediate_cat1 = (
                                    cross_matching_result_intermediate[:, : np.shape(Cat1)[1]]
                                )
                                cross_matching_result_intermediate_cat2 = (
                                    cross_matching_result_intermediate[
                                        :,
                                        np.shape(Cat1)[1] : np.shape(Cat1)[1]
                                        + np.shape(Cat2matched)[1],
                                    ]
                                )

                        # else:
                        # print('there are no counterparts in cat2')

                    all_zeros = not np.any(cross_matching_result_intermediate)
                    if all_zeros:
                        print("There are no counterpart at all in cat 2 for this tri1xel")
                        # pdb.set_trace()
                    else:
                        # print('the shape of cross_matching_result_intermediate_cat1 is',np.shape(cross_matching_result_intermediate_cat1))
                        # print('the shape of cross_matching_result_intermediate_cat2 is',
                        #      np.shape(cross_matching_result_intermediate_cat2))
                        # print('the shape of cross_matching_result_intermediate is',
                        #      np.shape(cross_matching_result_intermediate))
                        # print('ndim of cross_matching_result_intermediate_cat1) is 1?',
                        #      cross_matching_result_intermediate_cat1.ndim)
                        # print('the len of cross_matching_result_intermediate_cat1 is',np.shape(cross_matching_result_intermediate_cat1)[0])
                        # print('the len of cross_matching_result_intermediate_cat2 is',np.shape(cross_matching_result_intermediate_cat2)[0])
                        # print('the len of cross_matching_result_intermediate is',np.shape(cross_matching_result_intermediate)[0])
                        # if np.shape(cross_matching_result_intermediate_cat1)[0]!=np.shape(cross_matching_result_intermediate_cat2)[0]:
                        #    print('ndim of cross_matching_result_intermediate_cat1) is 1?',cross_matching_result_intermediate_cat1.ndim)
                        #    print('the shapes are not the same, probleme!')
                        #    print(cross_matching_result_intermediate_cat1)
                        #    print(cross_matching_result_intermediate_cat2)
                        #    print('np.shape(cross_matching_result_intermediate)[0] is',np.shape(cross_matching_result_intermediate)[0])
                        #    print('cross_matching_result_intermediate is',cross_matching_result_intermediate)
                        #    print('np.shape(cross_matching_result_w_nans[i,:]))',np.shape(cross_matching_result_w_nans[i,:]))
                        #    pdb.set_trace()
                        # if Verbose is True:
                        print(
                            f"The entries from catalog_1 ({Catname1}) :{cross_matching_result_intermediate_cat1}, cross-matched in catalog_2 ({Catname2}) are {cross_matching_result_intermediate_cat2}"
                        )
                        # pdb.set_trace()  # debug leftover, neutralized in Phase 0
                        # print('cross_matching_result is',cross_matching_result)
                        # print('Is the cross_matching_result the size of Ind?')#yes
                        # print(np.shape(cross_matching_result))
                        # print(len(Ind))
                        # print('Is the number of columns of cross_matching_result the sum of the number of columns of cat1 and cat2?')#yes
                        # print(np.shape(cross_matching_result))
                        # print(np.shape(Cat1))
                        # print(np.shape(cat2))
                        """
                                if (~isempty(InPar.QueryFun))
                                    % execute InPar.QueryFun
                                    % QueryFun can select specific sources (by some
                                    % attributes) from the matched Cat1 and Cat2

                                    FlagSelected       = InPar.QueryFun(Cat1,Cat2matched,InPar.QueryFunPar{:});
                                    % what to do with FlagSelected?
                                    Cat1        = Cat1(FlagSelected,:);
                                    Cat2matched = Cat2matched(FlagSelected,:);

                                end

                                if (~isempty(InPar.SaveFun))
                                    % execute InPar.SaveFun
                                    % Fun(Cat1,Cat2matched)
                                    InPar.SaveFun(Cat1,Cat2matched,InPar.SaveFunPar{:});
                                end
                            """

                        # print('np.shape(cross_matching_result_intermediate) is ',np.shape(cross_matching_result_intermediate))
                        # print(
                        #'np.shape(cross_matching_result_intermediate_cat1) is ', np.shape(cross_matching_result_intermediate_cat1))
                        # print(
                        #'np.shape(cross_matching_result_intermediate_cat2) is ', np.shape(cross_matching_result_intermediate_cat2))
                        # if np.shape(cross_matching_result_intermediate_cat1)[0]!=np.shape(cross_matching_result_intermediate)[0]:
                        #    print('pb!')
                        #    print('cross_matching_result_intermediate is',cross_matching_result_intermediate)
                        #    print('cross_matching_result_intermediate_cat1 is',cross_matching_result_intermediate_cat1)
                        #    print('cross_matching_result_intermediate_cat2 is', cross_matching_result_intermediate_cat2)
                        #    pdb.set_trace()

                        if save_in_one_file:
                            if not os.path.exists(output + "/cross-matching_result_full.txt"):
                                with open(output + "/cross-matching_result_full.txt", "ab") as f:
                                    if cross_matching_result_intermediate.ndim > 1:
                                        np.savetxt(
                                            f,
                                            cross_matching_result_intermediate,
                                            delimiter=",",
                                            header=header1 + "," + header2,
                                        )
                                    else:
                                        np.savetxt(
                                            f,
                                            cross_matching_result_intermediate[None],
                                            delimiter=",",
                                            header=header1 + "," + header2,
                                        )
                            else:
                                with open(output + "/cross-matching_result_full.txt", "ab") as f:
                                    if cross_matching_result_intermediate.ndim > 1:
                                        np.savetxt(
                                            f, cross_matching_result_intermediate, delimiter=","
                                        )
                                    else:
                                        np.savetxt(
                                            f,
                                            cross_matching_result_intermediate[None],
                                            delimiter=",",
                                        )
                        if save_in_separate_files:
                            if not os.path.exists(
                                output + f"/cross-matching_result_{Catname1}.txt"
                            ):
                                with open(
                                    output + f"/cross-matching_result_{Catname1}.txt", "ab"
                                ) as f:
                                    if cross_matching_result_intermediate_cat1.ndim > 1:
                                        np.savetxt(
                                            f,
                                            cross_matching_result_intermediate_cat1,
                                            delimiter=",",
                                            header=header1,
                                        )
                                    else:
                                        np.savetxt(
                                            f,
                                            cross_matching_result_intermediate_cat1[None],
                                            delimiter=",",
                                            header=header1,
                                        )
                            else:
                                with open(
                                    output + f"/cross-matching_result_{Catname1}.txt", "ab"
                                ) as f:
                                    if cross_matching_result_intermediate_cat1.ndim > 1:
                                        np.savetxt(
                                            f,
                                            cross_matching_result_intermediate_cat1,
                                            delimiter=",",
                                        )
                                    else:
                                        np.savetxt(
                                            f,
                                            cross_matching_result_intermediate_cat1[None],
                                            delimiter=",",
                                        )
                            if not os.path.exists(
                                output + f"/cross-matching_result_{Catname2}.txt"
                            ):
                                with open(
                                    output + f"/cross-matching_result_{Catname2}.txt", "ab"
                                ) as f:
                                    if cross_matching_result_intermediate_cat2.ndim > 1:
                                        np.savetxt(
                                            f,
                                            cross_matching_result_intermediate_cat2,
                                            delimiter=",",
                                            header=header2,
                                        )
                                    else:
                                        np.savetxt(
                                            f,
                                            cross_matching_result_intermediate_cat2[None],
                                            delimiter=",",
                                            header=header2,
                                        )
                            else:
                                with open(
                                    output + f"/cross-matching_result_{Catname2}.txt", "ab"
                                ) as f:
                                    if cross_matching_result_intermediate_cat2.ndim > 1:
                                        np.savetxt(
                                            f,
                                            cross_matching_result_intermediate_cat2,
                                            delimiter=",",
                                        )
                                    else:
                                        np.savetxt(
                                            f,
                                            cross_matching_result_intermediate_cat2[None],
                                            delimiter=",",
                                        )
                # time checker:
                # ongoing7 = time.time()
                # print(ongoing7 - ongoing6)
                # print(ongoing6 - ongoing5)#bcp
                # print(ongoing5 - ongoing4)
                # print(ongoing4-ongoing3)
                # print(ongoing3-ongoing2)#bcp
                # print(ongoing2-ongoing1)
                # print(ongoing1-start)
                # print(ongoing7-start)
                # pdb.set_trace()
            else:
                print(
                    f"None of the trixels of catalog_2 ({Catname2}) overlapping with trixel #{index_cat1} of catalog_1 ({Catname1}) has sources in it"
                )
                # pdb.set_trace()
        else:
            if Verbose:
                print(f"trixel #{index_cat1} of Catalog_1 ({Catname1}) is empty")
    if time_it:
        ongoing7 = time.time()
        print(f"it took {ongoing7 - start} seconds for the process to run")
