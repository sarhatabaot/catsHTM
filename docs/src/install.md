---
layout: base.liquid
title: Install
lede: Installing the catsHTM-py code. This does not download the catalogs themselves — see The format for how the data is obtained.
---

The **import** package is `catsHTM`; the **distribution** is `catshtm-py`.

## With uv (recommended)

```sh
uv add catshtm-py                                   # once published to PyPI
uv add git+https://github.com/sarhatabaot/catsHTM   # or straight from GitHub
```

## With pip

```sh
pip install catshtm-py
```

The import name is unchanged regardless of how you install:

```python
import catsHTM
print(catsHTM.__version__)
```

## Requirements

- **Python ≥ 3.10**
- Dependencies (installed automatically): `numpy`, `scipy`, `h5py`, `tqdm`,
  `hdf5storage`.

## The catalog data

The code and the catalog data are separate. The full HDF5/HTM catalog set is
large (~1.6 TB for everything), so you never need all of it. Two ways to get what
a query needs — pre-download a subset, or let `cone_search(fetch=True)` download
only the covering files on demand. See [Catalog data](/data/) for both, and
[The format](/format/) for how the files are laid out.
