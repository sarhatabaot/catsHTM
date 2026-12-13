# catsHTM

The `catsHTM` package is a tool for fast accessing and cross-matching large astronomical catalogs, originally written in `Matlab` by Eran O. Ofek. Here we present the Python version.

```python
>>> import catsHTM
>>> catsHTM.cone_search('FIRST',0,0,500)
```

> **This is `catsHTM-py`** — a modernized hard fork of
> [`maayane/catsHTM`](https://github.com/maayane/catsHTM), maintained at
> [`sarhatabaot/catsHTM`](https://github.com/sarhatabaot/catsHTM). The **import**
> package is still `catsHTM`; the **distribution** is `catshtm-py`. It targets
> Python ≥3.12, uses `uv` for tooling, ships a real test suite, and adds a
> **pluggable catalog registry** so a new catalog is data, not a code edit (and
> the MATLAB `.mat` column map is now optional). See [`DESIGN.md`](DESIGN.md) for
> the rework plan. Original algorithm and HDF5/HTM format by Eran O. Ofek; Python
> original by Maayane T. Soumagnac.

## Documentation

The HDF5/HTM format, designed to store and provide fast access for large astronomical catalogs (with >10^6 rows) is described in the [preliminary documentation](https://webhome.weizmann.ac.il/home/eofek/matlab/doc/catsHTM.html), together with the `Matlab` version.

The `catsHTM` package is also described in a paper by [Soumagnac & Ofek 2018](https://arxiv.org/abs/1805.02666).

## Authors & history

The **algorithm** and the **HDF5/HTM catalog format** were designed by **Eran O. Ofek** as part of the MATLAB Astronomy & Astrophysics Toolbox (Ofek 2014). The original **Python implementation** was written by **Maayane T. Soumagnac** ([maayane/catsHTM](https://github.com/maayane/catsHTM)); the format is described in [Soumagnac & Ofek 2018](https://arxiv.org/abs/1805.02666).

**catsHTM-py** ([sarhatabaot/catsHTM](https://github.com/sarhatabaot/catsHTM)) is a modernized fork by **Omer Oreg** ([@sarhatabaot](https://github.com/sarhatabaot)) and *the catsHTM-py contributors*: Python ≥3.12, `uv` tooling, a pluggable catalog registry, on-demand and bulk data download, a test suite, and self-hosted docs. It builds on — and preserves attribution to — the original work above.

Licensed under **Apache-2.0** (same as upstream). See [`LICENSE.txt`](LICENSE.txt) and [`NOTICE`](NOTICE).

## Credit

If you are using one of the large catalogs, or this tool, please give the specific reference and acknowledgments to the catalogs you used (see [list](https://webhome.weizmann.ac.il/home/eofek/matlab/doc/catsHTMcredit.html)) and add the following acknowledgment:

*The XXX catalog we use was formatted into the HDF5/HTM large catalog format as described in Soumagnac & Ofek (2018) and was developed as part of the Matlab Astronomy & Astrophysics Toolbox (Ofek 2014; ascl.soft 07005).*

[Bibtex entry for Soumagnac & Ofek 2018](http://adsabs.harvard.edu/cgi-bin/nph-bib_query?bibcode=2018arXiv180502666S&data_type=BIBTEX&db_key=PRE&nocookieset=1)

## How to obtain the formatted catalogs?

The catalog format is based on the HDF5 file format and HDF5 file access utilities, which are available on many platforms. The catalog format is designed to allow fast access for cone searches in the range of 1 arcsec to about 1 deg. For fast access, the sources are sorted into hierarchical triangular mesh (HTM).
The HDF5/HTM catalogs requires about 1.6TB of disk space.

The catalogs are available from:

* Web download is now available. See the [download instructions](https://wao-data.org/catsHTM/).
* If you have any question or encounter any prblem while trying to download, email **eran dot ofek at weizmann dot ac dot il** or **maayane dot soumagnac at weizmann dot ac dot il** .

## How to install the `catsHTM` code?

These instruction are for installing the catsHTM **code**, i.e. do not include the installation of the catalogs in HDF5 format. In order to download the catalogs, see section on 'How to obtain the formatted catalogs'.

### With uv (recommended)

```sh
uv add catshtm-py                                   # once published to PyPI
uv add git+https://github.com/sarhatabaot/catsHTM   # or straight from GitHub
```

### With pip

`pip install catshtm-py`

The import name is unchanged regardless of how you install:

```python
import catsHTM
```

### Python version

* `python >= 3.12`

### Required python packages

Installed automatically as dependencies: `numpy`, `scipy`, `h5py`, `tqdm`, `hdf5storage`.

## How to make a cone search with ``catsHTM``?

First, you need to specify the path to the directory where the HDF5 formatted catalogs where downloaded (default is `./data`). This will only work if you have previously downloaded the catalogs in HDF5 format (in order to download them, see section on ['How to obtain the formatted catalogs'](https://github.com/maayane/catsHTM#how-to-make-a-cone-search-with-catshtm)):

**catsHTM-py — on-demand download:** you can skip the manual download entirely. Pass `fetch=True` and `cone_search` fetches just the index and covering trixel file(s) into `catalogs_dir` on demand (a few MB per query; built-in catalogs know their mirror). See [Catalog data](docs/src/data.md).

```python
>>> import catsHTM
>>> cat, colcell, colunits = catsHTM.cone_search('GLADEplus', 4.56, 0.5, 30, catalogs_dir='./data', fetch=True)
```

**catsHTM-py — several locations:** list your folders and download servers once, and each catalog comes from the first one that has it. See [Catalog locations](docs/src/locations.md).

```python
>>> catsHTM.set_locations(['/data/my-catalogs', 'https://wao-data.org/catsHTM'])
>>> cat, colcell, colunits = catsHTM.cone_search('GLADEplus', 4.56, 0.5, 30)
```

For local files you've already downloaded, point `catalogs_dir` at them and omit `fetch`:

```python
>>> import catsHTM
>>> path='path/to/directory'
```

You can then call the `cone_search` function. For example, to look for the sources in a cone of 100 arcsec centered on RA=0 rad and DEC=0 rad, in the FIRST catalog, type:

```python
>>> cat,colcell, colunits=catsHTM.cone_search('FIRST',0,0,100,catalogs_dir=path)
```

The catalog lines corresponding to the sources within the cone are stored in the `numpy` array `cat`:

```python
>>> print(cat)
[[  6.28300408e+00  -7.24311612e-05   1.68128476e-01   7.59999990e-01
    6.70588255e-01   9.23669338e-02   4.30000019e+00   0.00000000e+00
    6.20000000e+01   7.13999987e+00   4.32999992e+00   5.32000008e+01
    2.45002071e+06   2.45247496e+06]]
```

If you set the optionnal argument verbose to be true, you will get a line with a summary of your search:

```python
>>> cat,colcell, colunits=catsHTM.cone_search('FIRST',0,0,100,catalogs_dir=path, verbose=True)
>>> print(cat)
*************
Catalog: FIRST; cone radius: 100 arcsec; cone center: (RA,DEC)=(0,0)
*************
[[  6.28300408e+00  -7.24311612e-05   1.68128476e-01   7.59999990e-01
    6.70588255e-01   9.23669338e-02   4.30000019e+00   0.00000000e+00
    6.20000000e+01   7.13999987e+00   4.32999992e+00   5.32000008e+01
    2.45002071e+06   2.45247496e+06]]
```

The names of the catalog columns are stored in the `numpy` array `colcell`

```python
>>> print(colcell)
['RA' 'Dec' 'SideProb' 'Fpeak' 'Fint' 'rms' 'Major' 'Minor' 'PosAng'
 'FitMajor' 'FitMinor' 'FitPosAng' 'StartMJD' 'StopMJD']
```

The units of the catalog columns are stored in the `numpy` array `colunits`

```python
>>> print(colunits)
['rad' 'rad' ' ' 'mJy' 'mJy' 'mJy' 'arcsec' 'arcsec' 'deg'
 'arcsec' 'arcsec' 'deg' 'MJD' 'MJD']
```

## How to match a list of objects against catalogs?

`match_objects` finds, for each of your objects, its nearest source in each catalog (or all of them, with `nearest=False`), for all the objects at once. See [Match objects](docs/src/match-objects.md).

```python
>>> result = catsHTM.match_objects(ra, dec, ['GLADEplus', 'GAIAEDR3'], radius=10, coord_units='deg')
>>> result['GLADEplus']['dist']   # arcsec; also 'object', 'n_within' and every catalog column
```

It replaces `sources_match`, which is deprecated.

## How to cross-match two catalogs with ``catsHTM``?

First, you need to specify the path to the directory where the HDF5 formatted catalogs where downloaded (default is `./data`). This will only work if you have previously downloaded the catalogs in HDF5 format (in order to download them, see section on ['How to obtain the formatted catalogs'](https://github.com/maayane/catsHTM#how-to-make-a-cone-search-with-catshtm)):

```python
>>> import catsHTM
>>> path='path/to/directory'
```

You then need to call the `xmatch_2cats` function. For example, to look for overlaps between the `FIRST` and `NVSS` catalogs:

```python
>>> catsHTM.xmatch_2cats('FIRST','NVSS',catalogs_dir=path)

Catalog_1 is FIRST (43688 trixels)
Catalog_2 is NVSS (43688 trixels)
************** I am building all the trixels relevant to our search **************
The number of trixels in the highest level, for FIRST is 32768
The number of trixels in the highest level, for NVSS is 32768
************** I am looking for overlapping trixels **************
I am looking for Catalog_2 (NVSS) trixels overlapping with the non-empty trixel #10921 of Catalog_1 (FIRST)
...
```

**To save the results, you need to specify `save_results==True`!**

By default, this will create a directory `./cross-matching_results`, where it will save three files:

1. `cross-matching_result_[name of catalog 1].txt`: the catalog entries of catalog 1 (e.g. FIRST) for which one or mors counterparts were found in catalog 2 (e.g. NVSS), within the search radius.
2. `cross-matching_result_[name of catalog 2].txt`: the catalog entries corresponding to the closest counterpart found in catalog 2 (e.g. NVSS)
3. `cross-matching_result_full.txt`: a file where the two above files were merged.

The header of all these files specify the catalog columns. Examples of such files, obtained when running the code for `FIRST` and `NVSS` as in the commands above can be found in the directory `cross-matching_results_test/`.

You can modify the location of the output files with the `output` keyword:

```python
>>> catsHTM.xmatch_2cats('FIRST','NVSS',catalogs_dir=path)
```

You can speed-up the run by leaving `save_results` to its default value (`False`), e.g., if you do not need to save the results and would rather [use the output of the cross-matching algorythm in your own function](https://github.com/maayane/catsHTM/blob/master/README.md#getting-information-on-the-cross-matched-sources-and-counterparts-and-running-your-own-function-on-the-outputs-of-the-cross-matcher).

You can also choose to only save the two separate files (1. and 2. in the list above), by setting the `save_in_one_file` keyword to `False`, or save only the large file (3. in the list above) by setting the `save_in_separate_files` keyword to `False`. E.g.:

```python
>>> catsHTM.xmatch_2cats('FIRST','NVSS',catalogs_dir=path,save_in_one_file=False)
```

You can modify the search radius (default is 2 arcsec) with the `Search_radius` keyword. E.g.

```python
>>> catsHTM.xmatch_2cats('FIRST','NVSS',Search_radius=5)
```

### Getting information on the cross-matched sources and counterparts and running your own function on the outputs of the cross-matcher

The `QueryAllFun` and `QueryAllFunPar` keywords allow you to define a function to be ran on the outputs of the cross-matching algorythm. `QueryAllFun` takes the following input arguments:

1. `Cat1`: the content of a trixel of catalog 1.
2. `Cat2`: the content of a trixel of catalog 2 overlapping with `Cat1`.
3. `Ind`: a list of dictionnaries, with one dictionnary per `Cat1`'s object having one or more counterparts in `Cat2`:
   * `Ind[i]["IndRef"]`: the index of the i-th `Cat1`'s source having one or more counterpart in `Cat2`
   * `Ind[i]["IndCat"]`: after sorting Cat2 by declination (``` cat2=Cat2[Cat2[:, 1].argsort(),] ``` if DEC is the second column of the catalog), `Ind[i]["IndCat"]` is the list of indices of the counterparts of the matched `Cat1`'s source.
   * `Ind[i]["Dist"]`: a vector of angular distances (radians) between the i-th `Cat1`'s source and its counterparts in `Cat2`.
4. `IndCatMinDist`: a vector, with as many elements as lines in `Cat1`, with 'nan' at lines where there is no counterpart in `Cat2`, and at line where there is, the index - in `Cat2` - of the closest counterpart.

You can write a `QueryAllFun` function e.g. to save or use one or all of the above informations.

An example of such a function, `Example_QueryAllFun`, is built in the code. Simply structure yours in the same way:

```python
def Your_QueryAllFun(Cat1,Ind,Cat2,IndCatMinDist,i,additionnal_args=[1,2,'hi']):
    return [your output]
```

The `QueryAllFunPar` keyword, if not `None`, must be a tuple which will be passed to the `additional_args` keyword of `Your_QueryAllFun`.

For example, runing the code with `QueryAllFun=Example_QueryAllFun` and `QueryAllFunPar=['test']` allows you to print `Cat1`, `Cat2`, `Ind` and `IndCatMinDist` and save the content of `Cat1` in a directory called `test`:

```python
>>> import catsHTM
>>> from catsHTM import Example_QueryAllFun
>>> catsHTM.xmatch_2cats('FIRST','APASS',catalogs_dir=path,QueryAllFun=Example_QueryAllFun,QueryAllFunPar=['test'])
```

### Example: cross-matching two catalogs and selecting objects based on a criterion on both catalogs

In the following example, we cross-match the GAIA and PS1 catalog, and select only objects based on a criterion on the GAIA parallax and the PS1 g-r color.

```python
import catsHTM
import math
import numpy as np
import pandas as pd
import os

def query_function_example(Cat1,Ind,Cat2,IndCatMinDist,i,additionnal_args):

    columns_in_crossmatchfile=additionnal_args[0]+additionnal_args[1]
    Verbose=additionnal_args[2]

    Nind=len(Ind)
    if Verbose==True:
        print('Nind',Nind)

    data_list=[]
    for si in range(Nind):
        if Verbose==True:
            print('Ind',Ind)
        I1=Ind[si]['IndRef'] # (Index of a Cat1's source having one or more counterpart in Cat2)
        I2 = int(Ind[si]['IndCat'][np.argmin(Ind[si]['Dist'])])
        if Verbose==True:
            print('IndCatMinDist',IndCatMinDist)
            print("Ind[si]['IndRef']",Ind[si]['IndRef'])
            print("Ind[si]['IndCat']",Ind[si]['IndCat'])
            print('I2, the index of the closest is',I2) # List of indexes of the Cat2's counterparts.

        gaia3_parallax     = cat1_cols.index('Plx')
        gaia3_parallax_err = cat1_cols.index('ErrPlx')
        ps1_g              = cat2_cols.index('gPSFMag')
        ps1_r              = cat2_cols.index('rPSFMag')

        parallax_constraint = 15   # constraint on the parallax: Parallax/Err > 15
        g_r_constraint      = -0.5 # constraint on the g-r color: (g-r) < -0.5
        
        
        # the criterion based on which we want to select the matches:
        cond=(Cat1[I1,gaia3_parallax]/Cat1[I1,gaia3_parallax_err] > parallax_constraint) & \
             (Cat2[I2,ps1_g]-Cat2[I2,ps1_r] < g_r_constraint) & \
             (Cat2[I2,ps1_g]-Cat2[I2,ps1_r] > -5.0 )

        if cond:
            if Verbose==True:
                print('Success.')
            data_line = {}
            for bli,blu in enumerate(np.hstack((Cat1[I1,:],Cat2[I2,:]))):
                data_line[columns_in_crossmatchfile[bli]]=blu
            data_list.append(data_line)
    data = pd.DataFrame(data_list)

    if len(data)>0:
        data['RA_gaia3'] *= 180./np.pi # Convert RA,Dec back to decimal degrees before saving.
        data['Dec_gaia3'] *= 180./np.pi
        data['RA_ps1'] *= 180./np.pi
        data['Dec_ps1'] *= 180./np.pi
        if not os.path.isfile("data_xmatch.csv"):
            # If the output file does not exist, then create it and save the header and data.
            data.to_csv('data_xmatch.csv'.format(i),index=False, mode='a', header=True)
        else:
            # Else if the output file does exist, then do not print the header line; only print the data.
            data.to_csv('data_xmatch.csv'.format(i),index=False, mode='a', header=False)
    return data
```

Then we run the xmatch_2cats function with this:

```python
    cat_path = "the/directory/where/you/have/your/HDF5/GAIA/and/PS1/catalogs"
    verbose=False

    galex_columns = ['RA_galex', 'Dec_galex', 'nuv_mag', 'nuv_magerr', 'fuv_mag', 'fuv_magerr', 'NUV_FWHM_WORLD', 'nuv_weight', 'fuv_weight']
    gaia_columns = ['RA_gaia3', 'Dec_gaia3', 'Epoch', 'ErrRA_gaia3', 'ErrDec_gaia3', 'Plx', 'ErrPlx', 'PMRA', 'ErrPMRA', 'PMDec', 'ErrPMDec', 'RA_Dec_Corr',
                    'NobsAst', 'ExcessNoise', 'ExcessNoiseSig', 'Chi2Ast', 'DofAst', 'NGphot', 'Mag_G', 'ErrMag_G', 'Mag_BP', 'ErrMag_BP',
                    'Mag_RP', 'ErrMag_RP', 'BPRP_Excess', 'RV', 'ErrRV', 'Teff', 'LogG', 'FeH']
    ps1_columns = ['RA_ps1', 'Dec_ps1', 'ErrRA_ps1', 'ErrDec_ps1', 'MeanEpoch', 'posMeanChi2', 'gPSFMag', 'gPSFMagErr', 'gpsfLikelihood', 'gMeanPSFMagStd',
                   'gMeanPSFMagNpt', 'gMeanPSFMagMin', 'gMeanPSFMagMax', 'rPSFMag', 'rPSFMagErr', 'rpsfLikelihood', 'rMeanPSFMagStd', 'rMeanPSFMagNpt',
                   'rMeanPSFMagMin', 'rMeanPSFMagMax', 'iPSFMag', 'iPSFMagErr', 'ipsfLikelihood', 'iMeanPSFMagStd', 'iMeanPSFMagNpt', 'iMeanPSFMagMin',
                   'iMeanPSFMagMax', 'zPSFMag', 'zPSFMagErr', 'zpsfLikelihood', 'zMeanPSFMagStd', 'zMeanPSFMagNpt', 'zMeanPSFMagMin', 'zMeanPSFMagMax',
                   'yPSFMag', 'yPSFMagErr', 'ypsfLikelihood', 'yMeanPSFMagStd', 'yMeanPSFMagNpt', 'yMeanPSFMagMin', 'yMeanPSFMagMax']

    cat1_cols = gaia_columns
    cat2_cols = ps1_columns

    catsHTM.xmatch_2cats('GAIAEDR3','PS1',Search_radius=4,QueryAllFun=query_function_example,QueryAllFunPar=[cat1_cols, cat2_cols, verbose],
                     catalogs_dir=cat_path,Verbose=verbose,save_results=False,save_in_one_file=False,
                     save_in_separate_files=False,output='./cross-matching_results',time_it=False,Debug=False)
```

### Specification of other default parameters

Other default parameters, such as the files and datasets naming format, can be edited in the python file `params.py` (type `pip show catsHTM` in the comand line to see where `params.py` is stored).

## What are the available catalogs?

All the catalogs on [wao-data's catalog list](https://wao-data.org/catsHTM/catsHTM_catalogs.html) are built in, and can be downloaded as you need them:

| Input name | Catalog | Sources | Reference |
|---|---|---|---|
| `AKARI` | AKARI mid IR all-sky catalog | 870,973 | Ishihara et al. 2010 |
| `APASS` | AAVSO Photometric All Sky Survey (APASS) DR9 | 55,395,425 | Henden et al. 2015 |
| `Cosmos` | COSMOS multi band photometry | 438,226 | Capak et al. 2007 |
| `DECaLS10` | The DESI Legacy Imaging Surveys Data Release 10 | 2,823,727,762 | Dey et al. 2019 |
| `DESIdr1zpix` | DESI DR1 zpix with non-NaN redshift | 23,064,432 | DESI Collaboration 2025 (DR1) |
| `EuclidDR1` | Euclid DR1 Wide Survey MER catalog (VIS, Y, J, H fluxes, shape, flags) with PHZ and SPE classification and SPE redshift (for reliable z use SPE_zProb>=0.99) | 888,152,165 | Euclid Collaboration 2026 (DR1) |
| `EuclidDR1deep` | Euclid DR1 Deep Fields MER catalog, same columns as EuclidDR1 (for reliable z use SPE_zProb>=0.99) | 51,820,952 | Euclid Collaboration 2026 (DR1) |
| `FIRST` | The FIRST 21cm radio survey catalog | 946,432 | Helfand et al. 2015 |
| `ForcedPhotList` | A merge of GAIA WD catalog + AGN + CVs from SIMBAD + FRBs (localization <1.5 arcsec) | 4,169,613 |  |
| `GAIADR1` | GAIA-DR1 catalog | 1,142,679,769 | Gaia collaboration et al. 2016 |
| `GAIADR2` | GAIA-DR2 catalog | 1,692,968,445 | Gaia collaboration et al. 2018 |
| `GAIADR3` | GAIA-DR3 catalog | 1,811,709,771 | Gaia collaboration et al. 2022 |
| `GAIADR3extraGal` | GAIA-DR3 galaxy candidates | 4,842,342 | Gaia collaboration et al. 2022 |
| `GAIADR3spec` | GAIA-DR3 catalog / low resolution spectra / 30M; FCONT = Gaia neighbor light within 30" in a 7.5" aperture, as a fraction of the star's own light | 34,468,213 | Gaia collaboration et al. 2022 |
| `GAIADR3var` | GAIA-DR3 catalog / variable sources | 9,976,881 | Gaia collaboration et al. 2022 |
| `GAIADR4` | GAIA-DR4 catalog / gaia_source, 2.0B sources, all numeric columns (131), epoch J2017.5; source_id split into hi/lo 32-bit halves | 2,000,033,276 | Gaia collaboration 2026 (Gaia DR4) |
| `GAIADR419` | GAIA-DR4 catalog / G<19 subset of GAIADR4 (574M sources, 131 columns) | 573,793,634 | Gaia collaboration 2026 (Gaia DR4) |
| `GAIADR4slim` | GAIA-DR4 catalog / 16 columns of GAIADR4 (astrometry, G/BP/RP, ruwe, RV, source_id), all 2.0B sources | 2,000,033,276 | Gaia collaboration 2026 (Gaia DR4) |
| `GAIADR4spec` | GAIA-DR4 catalog / low resolution XP spectra sampled at 336-1020 nm every 2 nm (GaiaXPy), G<16, 77M; same layout as GAIADR3spec except cols 3-6 (exact source_id in three 21-bit parts, G); FCONT (col 701) from GAIADR4 neighbors | 76,751,751 | Gaia collaboration 2026 (Gaia DR4) |
| `GAIAEDR3` | GAIA-EDR3 catalog | 1,811,709,771 | Gaia collaboration et al. 2021 |
| `GALEXAIS` | Revised catalog of GALEX Ultraviolet Sources | 82,992,088 | Bianchi et al. 2017 |
| `GLADEp` | GLADE+ galaxy and quasar catalog (glade.elte.hu) | 23,181,750 | Dalya et al. 2021 |
| `IPHAS` | INT Photometric Hα Survey of the Northern Galactic Plane (IPHAS DR2) | 205,773,220 | Barentsen et al. 2014 |
| `IRACgc` | Spitzer IRAC galactic center catalog | 1,065,565 | Ramírez et al 2008 |
| `LoTSS_DR3` | The LOFAR Two-metre Sky Survey: Third Data Release | 13,667,877 | Shimwell et al. 2026 |
| `MergedCat` | Merged catalog | 8,472,141,688 | Ofek et al. (in prep.) |
| `NEDz` | NED objects with a redshift, as of 2026-05-12 | 11,170,980 | Helou et al. 1991 |
| `NVSS` | NVSS 21cm radio source catalog | 1,773,486 | Condon et al. 1998 |
| `PGC` | The HYPERLEDA catalog of galaxies | 983,263 | Paturel et al. 2003 |
| `PS1` | The Pan-STARRS DR1 catalog | 2,612,438,308 | Chambers et al. 2016 |
| `PS1DR2` | The Pan-STARRS release 1 (PS1) DR2 catalog | 1,868,014,414 | Magnier et al. 2020 |
| `PTFpc` | The PTF photometric catalog | 21,167,679 | Ofek et al. 2012 |
| `QSO1M` | QSO 1M catalog | 1,573,824 | Flesch et al. 2021 |
| `ROSATfsc` | The ROSAT faint source catalog | 105,924 | Voges et al. 2000 |
| `SAGE` | Spitzer SAGE (LMC+SMC survey) catalog | 9,094,829 | Meixner et al. 2006 |
| `SDSSDR10` | SDSS-DR10 source catalog | 447,279,862 | Alam et al. 2015 |
| `SDSSoffset` | SDSS-DR14 source catalog with color offsets | 164,003,158 | Alam et al. 2015 |
| `SkyMapper` | SkyMapper DR1 catalog (to magnitude 19) | 285,159,192 | Wolf et al. 2018 |
| `SpecSDSS` | SDSS-DR14 spectroscopic catalog | 4,311,570 | Abolfathi et al. 2018 |
| `SpecSDSSDR17` | SDSS-DR17 spectroscopic catalog | 5,801,200 | Abdurrouf et al. 2022 |
| `TMASS` | 2MASS catalog | 470,992,968 | Cutri et al. 2003 |
| `TMASSxsc` | 2MASS extended source catalog | 1,647,599 | Cutri et al. 2003 |
| `UCAC4` | The UCAC-4 astrometric catalog | 113,780,093 | Zacharias et al. 2013 |
| `UKIDSS` | UKIDSS-DR9 Large Area Survey | 79,333,515 | Lawrence et al. 2007 |
| `unWISE` | The unWISE catalog | 2,214,716,847 | Schlafly et al. 2019 |
| `URAT1` | The First U.S. Naval Observatory Robotic Astrometric Telescope Catalog | 227,147,038 | Zacharias et al. 2015 |
| `VISTAviking` | The VISTA Kilo-degree Infrared Galaxy (VIKING) Survey | 34,360,912 | Edge et al. 2013 |
| `VLASSep1` | The VLASS radio survey / epoch 1 | 3,381,277 | Gordon et al. 2021 |
| `VSTatlas` | The VLT Survey Telescope ATLAS | 106,556,499 | Shanks et al. 2015 |
| `VSTkids` | The third data release of the Kilo-Degree Survey (KiDS DR3) | 48,735,820 | de Jong et al. 2017 |
| `WDEDR3` | GAIA-EDR3 WD catalog | 1,280,266 | Gentile Fusillo et al. 2021 |
| `WDEDR3maincat` | GAIA-EDR3 WD catalog, all columns | 1,280,266 | Gentile Fusillo et al. 2021 |
| `WISE` | The WISE IR catalog | 563,908,072 | Cutri et al. 2012 |
| `XMM` | The XMM-Newton serendipitous survey (3XMM-DR7) | 727,790 | Traulsen et al. 2019 |

These are also built in, and on wao-data, though not on its list:

| Input name | Catalog | Note |
|---|---|---|
| `AAVSO_VSX` | AAVSO International Variable Star Index (VSX) | |
| `CRTS_per_var` | Catalina Real-Time Transient Survey periodic variables | |
| `GLADEplus` | GLADE+ galaxy catalog | Another build of `GLADEp`, with the GLADE and PGC numbers and the object type |
| `DECaLS` | DECaLS DR5 | |
| `HSCv2` | Hubble Source Catalog v2 | |
| `ztfSrcLCDR1` | Where each ZTF DR1 source's light curve is in the light-curve files | The light-curve files themselves are not on wao-data |
| `ztfDR1var` | ZTF DR1 variable star candidates | wao-data lacks 200 of its 256 files |

`GALEX` is the name of older local copies of `GALEXAIS`. `NOAO` is not on wao-data.

Up to version 0.5.0, `NEDz` was the copy of 2018-05-02: 7,154,168 sources, with the columns RA, Dec, ObjType, Velocity, z, RedshiftType, Mag and Filter. The 2026 copy has RA, Dec, z, zunc and PretypeCode, so code that reads its columns by number needs updating. To keep using the 2018 copy, which is still on wao-data:

```python
from catsHTM.registry import Catalog, register

register(Catalog(name="NEDz", cat_dir="NED/20180502"))
```

## How to create a catalog from your own table?

`create_catalog` turns an Astropy `Table`, a pandas `DataFrame` or a 2-D NumPy array into a catsHTM catalog:

```python
import catsHTM

catsHTM.create_catalog(table, "MYSURVEY", "./data", coord_units="deg")
cat, colcell, colunits = catsHTM.cone_search("MYSURVEY", ra_rad, dec_rad, 10, catalogs_dir="./data")
```

See [Create a catalog](docs/src/create-a-catalog.md) for the options.

## How to add your own catalog? (the registry)

Catalogs live in a **registry** (`catsHTM.registry`). The names above are seeded
built-ins; adding a new catalog is data, not a code change — and it does **not**
require the MATLAB `<cat>_htmColCell.mat` column file.

```python
import catsHTM
from catsHTM.registry import Catalog, register

register(Catalog(
    name="MYSURVEY",            # the name you pass to cone_search / xmatch
    cat_dir="MYSURVEY",         # on-disk subdirectory (defaults to `name`)
    ncat_in_file=100,           # trixels grouped per HDF5 file
    columns={"ra": 0, "dec": 1, "mag": 5},  # optional: names the columns, no .mat needed
))

cat, colcell, colunits = catsHTM.cone_search("MYSURVEY", ra_rad, dec_rad, 10)
# colcell -> ['ra', 'dec', 'col2', 'col3', 'col4', 'mag', ...]
```

When a catalog provides a `columns` map, `cone_search` uses it directly and skips
the `.mat`. If neither a `columns` map nor a `.mat` is present, generic names
(`col0`, `col1`, …) are returned. The built-in `GLADEplus`, `GAIAEDR3` and `WISE`
ship with column maps already.

Catalogs can also be contributed by a **plugin** package: expose an
[entry point](https://packaging.python.org/en/latest/specifications/entry-points/)
in the group `catshtm.catalogs` pointing at a callable that returns one or more
`Catalog` objects, and they are registered automatically on `import catsHTM`.

## How to access the catalog of ZTF variable sources from Ofek et al. 2020 with ``catsHTM``?

The routine `read_ztf_HDF_matched` allows access the catalogs presented in Ofek et al 2020.

The path to the directory where the HDF5 formatted light curves where downloaded needs to be specified first (default is `.`). These light-curve files (`ztfLCDR1_<field>.hdf5`) are not on wao-data, so you need a copy of your own.

The other arguments of the routine are (1) the ZTF field number, (2) an array with the [start end] lines to read. The lines for a given source are available in I1 and I2 in the `ztfSrcLCDR1` catsHTM catalog.

```python
>>> import catsHTM
>>> path='path/to/directory'
>>> Cat,ColCel=catsHTM.read_ztf_HDF_matched(815,[10,25],path=path)
>>> print(Cat)
[[  5.84743309e+04   1.84250000e+01   4.90000000e-02   9.80000000e-02
    0.00000000e+00]
 [  5.84405160e+04   1.83110000e+01   4.50000000e-02   8.90000000e-02
    0.00000000e+00]
 [  5.83755087e+04   1.83670000e+01   4.70000000e-02   9.40000000e-02
    0.00000000e+00]
 [  5.84643027e+04   1.83350000e+01   4.60000000e-02   1.09000000e-01
    0.00000000e+00]
 [  5.84254711e+04   1.83920000e+01   4.80000000e-02   1.02000000e-01
    0.00000000e+00]
 [  5.84434111e+04   1.83710000e+01   4.70000000e-02   8.90000000e-02
    0.00000000e+00]
 [  5.84615229e+04   1.83350000e+01   4.60000000e-02   9.30000000e-02
    0.00000000e+00]
 [  5.83695057e+04   1.84010000e+01   4.80000000e-02   1.01000000e-01
    0.00000000e+00]
 [  5.84562872e+04   1.83250000e+01   4.50000000e-02   8.90000000e-02
    0.00000000e+00]
 [  5.84503844e+04   1.83100000e+01   4.50000000e-02   1.00000000e-01
    0.00000000e+00]
 [  5.82311746e+04   1.83100000e+01   4.50000000e-02   8.10000000e-02
    0.00000000e+00]
 [  5.82211967e+04   1.83870000e+01   4.80000000e-02   1.07000000e-01
    3.27680000e+04]
 [  5.82431606e+04   1.83440000e+01   4.60000000e-02   7.70000000e-02
    0.00000000e+00]
 [  5.84373895e+04   1.83480000e+01   4.60000000e-02   9.70000000e-02
    0.00000000e+00]
 [  5.82241671e+04   1.83120000e+01   4.50000000e-02   7.80000000e-02
    3.27680000e+04]
 [  5.84344523e+04   1.84180000e+01   4.90000000e-02   9.80000000e-02
    0.00000000e+00]]
>>> print(ColCel)
['HMJD' 'Mag' 'MagErr' 'ColorCoef' 'Flags']
```
