"""Turn a user's table into the clean matrix that the catalog writers need.

Accepts an Astropy ``Table``, a pandas ``DataFrame`` or a 2-D array, recognized by
their attributes so that neither library is required. Everything that can be wrong
with the input is caught here, before any file is written.
"""

from __future__ import annotations

import os
import warnings
from collections.abc import Iterable, Iterator, Mapping, Sequence
from typing import NamedTuple

import numpy as np

_MAX_EXACT_INT = 2**53  # float64 holds every integer up to here
_UNITS = {
    **dict.fromkeys(("deg", "degree", "degrees"), "deg"),
    **dict.fromkeys(("rad", "radian", "radians"), "rad"),
}
_PACKAGE = os.path.dirname(__file__) + os.sep
# Above pi/2 only by the rounding of a float32.
_DEC_TOLERANCE = 1e-6


class Column(NamedTuple):
    name: str
    values: object  # array-like, possibly masked
    unit: str  # "" if unknown


class Sources(NamedTuple):
    """``data`` is float64 ``[sources, columns]`` with RA and Dec [rad] first."""

    data: np.ndarray
    names: list[str]
    units: list[str]
    dropped: list[str]  # names of the columns left out


def is_table(data) -> bool:
    return (
        hasattr(data, "colnames")  # Astropy Table / QTable
        or (hasattr(data, "columns") and hasattr(data, "iloc"))  # pandas DataFrame
        or isinstance(data, np.ndarray)
    )


def is_chunks(data) -> bool:
    """Whether ``data`` is a sequence of tables rather than one table."""
    if is_table(data) or isinstance(data, (str, bytes, Mapping)):
        return False
    return isinstance(data, Iterable)


def clean_chunks(chunks, *args) -> Iterator[Sources]:
    """``clean`` each table in turn. They must agree on their columns; the first one
    decides which are kept. Tables with no rows are skipped."""
    seen: set[str] = set()  # warnings already given
    first = None
    number = 0  # not enumerate(), which would keep the previous chunk in memory
    for chunk in chunks:
        number += 1
        if is_table(chunk) and len(chunk) == 0:
            continue
        try:
            sources = clean(chunk, *args, seen=seen)
            if first is None:
                first = sources._replace(data=None)
            else:
                sources = _conform(sources, first)
        except (ValueError, TypeError) as error:
            kind = TypeError if isinstance(error, TypeError) else ValueError
            raise kind(f"chunk {number}: {error}") from error
        del chunk  # or it stays in memory while the next one is made
        yield sources
        del sources
    if first is None:
        raise ValueError("the table has no rows")


def _conform(sources, first) -> Sources:
    """Give a chunk the columns of the first chunk, in its order."""
    if sources.names == first.names and sources.units == first.units:
        return sources
    if set(sources.names + sources.dropped) != set(first.names + first.dropped):
        raise ValueError(
            f"its columns ({', '.join(sources.names + sources.dropped)}) differ from "
            f"the first chunk's ({', '.join(first.names + first.dropped)})"
        )
    text = [name for name in first.names if name not in sources.names]
    if text:
        raise ValueError(f"not numeric, but numeric in the first chunk: {', '.join(text)}")
    order = [sources.names.index(name) for name in first.names]
    if [sources.units[i] for i in order] != first.units or order[:2] != [0, 1]:
        raise ValueError("its units or coordinate columns differ from the first chunk's")
    return first._replace(data=sources.data[:, order])


def clean(
    data, ra, dec, coord_units=None, column_names=None, column_units=None, *, seen=None
) -> Sources:
    """Validate and convert a table. Raises ``ValueError`` / ``TypeError`` if it cannot
    make a usable catalog, and warns about anything it has to drop or round, except
    the warnings in the set ``seen``, to which it adds."""
    seen = set() if seen is None else seen
    columns = _read_columns(data, column_names)
    _check_names([column.name for column in columns])
    columns = _apply_units(columns, column_units)
    if len({len(column.values) for column in columns}) > 1:
        raise ValueError("columns differ in length")

    i_ra, i_dec = _find(columns, ra, "ra"), _find(columns, dec, "dec")
    if i_ra == i_dec:
        raise ValueError("ra and dec are the same column")
    for i in (i_ra, i_dec):
        if not _is_numeric(columns[i].values):
            raise TypeError(f"coordinate column {columns[i].name!r} is not numeric")
    to_radians = [_coordinate_unit(columns[i], coord_units) == "deg" for i in (i_ra, i_dec)]

    others = [i for i in range(len(columns)) if i not in (i_ra, i_dec)]
    dropped = [columns[i].name for i in others if not _is_numeric(columns[i].values)]
    others = [i for i in others if columns[i].name not in dropped]
    order = [i_ra, i_dec, *others]
    n_rows = len(columns[i_ra].values)
    if n_rows == 0:
        raise ValueError("the table has no rows")

    matrix = np.empty((n_rows, len(order)))
    for k, i in enumerate(order):
        matrix[:, k] = _to_float(columns[i].values)
    _clean_coordinates(matrix, to_radians)

    # Only now, so that input which is refused does not also warn.
    if dropped:
        _warn(f"dropped columns that do not hold one number per row: {', '.join(dropped)}", seen)
    rounded = [columns[i].name for i in order if _loses_digits(columns[i].values)]
    if rounded:
        _warn(
            "integers above 2**53 are not stored exactly, because catalogs hold float64: "
            + ", ".join(rounded),
            seen,
        )
    single = [columns[i].name for i in (i_ra, i_dec) if _is_low_precision(columns[i].values)]
    if single:
        _warn(f"coordinates stored as float32 or less lose precision: {', '.join(single)}", seen)

    units = ["rad", "rad", *(columns[i].unit for i in others)]
    return Sources(matrix, [columns[i].name for i in order], units, dropped)


def _warn(message, seen):
    if message not in seen:
        seen.add(message)
        # shown at the line of the user's code that called this package
        warnings.warn(f"catsHTM: {message}", skip_file_prefixes=(_PACKAGE,), stacklevel=2)


def _read_columns(data, column_names) -> list[Column]:
    if hasattr(data, "colnames"):  # Astropy Table / QTable
        _no_names(column_names)
        return [Column(str(n), *_astropy_column(data[n])) for n in data.colnames]
    if hasattr(data, "columns") and hasattr(data, "iloc"):  # pandas DataFrame
        _no_names(column_names)
        # by position: a duplicated name would select several columns
        return [Column(str(n), data.iloc[:, i], "") for i, n in enumerate(data.columns)]
    if isinstance(data, np.ndarray):
        if data.ndim != 2 or data.dtype.names is not None:
            raise TypeError("an array must be a plain two-dimensional array")
        if column_names is None:
            raise ValueError("column_names is required for an array")
        if isinstance(column_names, str) or len(column_names) != data.shape[1]:
            raise ValueError(f"column_names must list {data.shape[1]} names")
        return [Column(str(n), data[:, i], "") for i, n in enumerate(column_names)]
    raise TypeError(
        "data must be an Astropy Table, a pandas DataFrame or a 2-D NumPy array, "
        f"not {type(data).__name__}"
    )


def _no_names(column_names):
    if column_names is not None:
        raise ValueError("column_names is only for arrays; rename the table's columns instead")


def _astropy_column(column):
    unit = getattr(column, "unit", None)
    unit = "" if unit is None else str(unit)
    # a Quantity keeps its numbers in .value, and a masked one splits them further
    if hasattr(column, "to_value"):
        column = column.value
    if hasattr(column, "unmasked"):
        column = np.ma.array(column.unmasked, mask=column.mask)
    return column, unit


def _check_names(names):
    if not names:
        raise ValueError("the table has no columns")
    duplicates = sorted({name for name in names if names.count(name) > 1})
    if duplicates:
        raise ValueError(f"duplicate column names: {', '.join(duplicates)}")


def _apply_units(columns, column_units):
    if column_units is None:
        return columns
    if isinstance(column_units, Mapping):
        unknown = set(column_units) - {column.name for column in columns}
        if unknown:
            raise ValueError(f"column_units names unknown columns: {', '.join(map(str, unknown))}")
        return [c._replace(unit=str(column_units.get(c.name, c.unit) or "")) for c in columns]
    if isinstance(column_units, str) or not isinstance(column_units, Sequence):
        raise TypeError("column_units must be a list, or a dict of column name to unit")
    if len(column_units) != len(columns):
        raise ValueError(f"column_units must list {len(columns)} units")
    return [c._replace(unit=str(u or "")) for c, u in zip(columns, column_units, strict=True)]


def _find(columns, wanted, argument) -> int:
    """Index of a column given by position or name; an inexact case is accepted if
    it is unambiguous."""
    names = [column.name for column in columns]
    if isinstance(wanted, (int, np.integer)) and not isinstance(wanted, bool):
        if not 0 <= wanted < len(names):
            raise ValueError(f"{argument}={wanted} is out of range for {len(names)} columns")
        return int(wanted)
    if wanted in names:
        return names.index(wanted)
    matches = [i for i, name in enumerate(names) if name.lower() == str(wanted).lower()]
    if len(matches) == 1:
        return matches[0]
    problem = "matches several columns" if matches else "is not a column"
    raise ValueError(f"{argument}={wanted!r} {problem}; the columns are: {', '.join(names)}")


def _coordinate_unit(column, coord_units) -> str:
    if coord_units is not None and coord_units not in ("deg", "rad"):
        raise ValueError(f"coord_units must be 'deg' or 'rad', not {coord_units!r}")
    if not column.unit:
        if coord_units is None:
            raise ValueError(
                f"column {column.name!r} has no unit; pass coord_units='deg' or coord_units='rad'"
            )
        return coord_units
    unit = _UNITS.get(column.unit.lower())
    if unit is None:
        raise ValueError(f"column {column.name!r} is in {column.unit!r}; use degrees or radians")
    if coord_units is not None and coord_units != unit:
        raise ValueError(
            f"column {column.name!r} is in {column.unit!r}, but coord_units is {coord_units!r}"
        )
    return unit


def _kind(values) -> str:
    return getattr(getattr(values, "dtype", None), "kind", "O")


def _is_numeric(values) -> bool:
    return _kind(values) in "biuf" and getattr(values, "ndim", 1) == 1


def _is_low_precision(values) -> bool:
    return _kind(values) == "f" and values.dtype.itemsize < 8


def _present(values) -> np.ndarray:
    """The values that are not missing, in their own type."""
    if hasattr(values, "dropna"):
        return values.dropna().to_numpy()
    return np.ma.compressed(values) if np.ma.isMaskedArray(values) else np.asarray(values)


def _loses_digits(values) -> bool:
    if _kind(values) not in "iu":
        return False
    present = _present(values)
    return bool(((present > _MAX_EXACT_INT) | (present < -_MAX_EXACT_INT)).any())


def _to_float(values) -> np.ndarray:
    """As float64, with missing values as NaN."""
    if hasattr(values, "dropna"):
        return values.to_numpy(dtype=np.float64, na_value=np.nan)
    if np.ma.isMaskedArray(values):
        return np.ma.filled(values.astype(np.float64), np.nan)
    return np.asarray(values, dtype=np.float64)


def _clean_coordinates(matrix, to_radians):
    """Convert, check and wrap the first two columns, in place."""
    for k, convert in enumerate(to_radians):
        if convert:
            matrix[:, k] = np.radians(matrix[:, k])
    bad = ~np.isfinite(matrix[:, :2]).all(axis=1)
    if bad.any():
        raise ValueError(
            f"{bad.sum()} rows have a missing RA or Dec (the first is row {bad.argmax()}); "
            "remove them"
        )
    dec = matrix[:, 1]
    bad = np.abs(dec) > np.pi / 2 + _DEC_TOLERANCE
    if bad.any():
        raise ValueError(
            f"{bad.sum()} rows have a Dec beyond 90 degrees (the first is row {bad.argmax()}); "
            "check the column and its units"
        )
    np.clip(dec, -np.pi / 2, np.pi / 2, out=dec)
    ra = matrix[:, 0]
    np.mod(ra, 2 * np.pi, out=ra)
    ra[ra == 2 * np.pi] = 0.0  # what a tiny negative RA rounds to
