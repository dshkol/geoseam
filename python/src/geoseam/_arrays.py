"""Columns and vectors as arrays, and measures of a set of regions."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from geopandas.array import GeometryDtype
from numpy.typing import NDArray

from . import _core
from ._checks import GeoseamError, count, flag, limit, listed, places, region_range
from ._neighbours import pairs_from_nb


def is_geometry(values: Any) -> bool:
    return isinstance(getattr(values, "dtype", None), GeometryDtype)


def variables(data: pd.DataFrame, columns: Any) -> tuple[list[Any], NDArray[np.float64]]:
    """The names of the columns to compare places on, and their values with one row per place."""
    if columns is None or isinstance(columns, (set, frozenset, dict)):
        raise GeoseamError("columns must be the name of a column, or a list of names.")
    try:
        single = isinstance(columns, str) or not pd.api.types.is_list_like(columns) or columns in data.columns
    except TypeError:  # a list or an array cannot be a name
        single = False
    names = [columns] if single else list(columns)
    missing = [c for c in names if c not in data.columns]
    if missing:
        raise GeoseamError(f"data has no column {listed(repr(c) for c in missing)}.")
    twice = [c for c in dict.fromkeys(names) if names.count(c) > 1 or isinstance(data[c], pd.DataFrame)]
    if twice:
        raise GeoseamError(f"More than one column is called {listed(repr(c) for c in twice)}; each variable can be used once.")
    names = [c for c in names if not is_geometry(data[c])]
    if not names:
        raise GeoseamError("give at least one numeric column to compare places on, besides the geometry.")
    bad = [c for c in names if not is_number(data[c])]
    if bad:
        raise GeoseamError(
            f"The variables must be numeric, and {listed(repr(c) for c in bad)} {'is' if len(bad) == 1 else 'are'} not. "
            "Leave them out, or convert them with pandas.to_numeric()."
        )
    return names, np.column_stack([floats(data[c]) for c in names])


def named_column(data: pd.DataFrame | None, x: Any, use: str) -> Any:
    """The column called `x`, or `x` itself if it is not a name."""
    if not pd.api.types.is_scalar(x):
        return x
    if data is None:
        raise GeoseamError(f"There are no columns here, so {x!r} cannot be {use}. Give a value for each place.")
    if x not in data.columns:
        raise GeoseamError(f"data has no column {x!r} to use as {use}.")
    column = data[x]
    if isinstance(column, pd.DataFrame):
        raise GeoseamError(f"More than one column is called {x!r}, so it cannot be {use}.")
    return column


def is_number(values: pd.Series) -> bool:
    return pd.api.types.is_numeric_dtype(values.dtype) and not pd.api.types.is_complex_dtype(values.dtype)


def floats(values: pd.Series) -> NDArray[np.float64]:
    if isinstance(values.dtype, pd.SparseDtype):
        values = values.sparse.to_dense()
    return values.to_numpy(dtype=np.float64, na_value=np.nan)


def one_per_place(values: Any, index: pd.Index, what: str) -> pd.Series:
    """Values in the order of the places: a Series is matched by its index, anything else goes by position."""
    if isinstance(values, pd.Series):
        if values.index.equals(index):
            return values.reset_index(drop=True)
        if not (index.is_unique and values.index.is_unique):
            raise GeoseamError(
                f"{what} is a Series whose index differs from that of data, and with repeats in an index they cannot be "
                "matched. Use its .to_numpy() to go by position."
            )
        at = values.index.get_indexer(index)
        if (at < 0).any():
            raise GeoseamError(
                f"{what} is a Series without a value for {places(index[at < 0])}. It is matched by its index; use its "
                ".to_numpy() to go by position."
            )
        return values.iloc[at].reset_index(drop=True)
    if not pd.api.types.is_list_like(values) or isinstance(values, (set, frozenset, dict, pd.DataFrame)):
        raise GeoseamError(
            f"{what} must have a value for each place, as a column, a Series or an array, not {type(values).__name__}."
        )
    if np.ndim(values) != 1 or len(values) != len(index):
        shape = " by ".join(str(v) for v in np.shape(values))
        raise GeoseamError(f"{what} must have one value for each of the {count(len(index), 'place')}, and it has {shape}.")
    return pd.Series(values).reset_index(drop=True)


def place_weights(values: Any, index: pd.Index) -> NDArray[np.float64]:
    series = one_per_place(values, index, "weight")
    if not is_number(series) or pd.api.types.is_bool_dtype(series.dtype):
        raise GeoseamError("weight must be numeric.")
    weight = floats(series)
    bad = (weight < 0) | np.isinf(weight)
    if bad.any():
        raise GeoseamError(f"weight must not be negative or infinite. Look at {places(index[bad])}.")
    return weight


def matrix(X: Any) -> NDArray[np.float64]:
    """One row per place and one column per variable, for regions() and variance_explained()."""
    if isinstance(X, pd.DataFrame):
        return variables(X, X.columns)[1]
    if isinstance(X, np.ma.MaskedArray):
        raise GeoseamError("X must not be a masked array; use X.filled(numpy.nan).")
    try:
        X = np.asarray(X, dtype=np.float64)
    except (TypeError, ValueError) as e:
        raise GeoseamError("X must hold numbers.") from e
    X = X[:, None] if X.ndim == 1 else X
    if X.ndim != 2 or X.size == 0:
        raise GeoseamError("X must have one row per place and one column per variable.")
    return X


def _mean(v: NDArray[np.float64]) -> float:
    # Added up in order, in the longest type there is, and corrected once, as mean() in R does: the core then gets the
    # same numbers in both languages to the last bit, and so gives the same regions.
    v = v.astype(np.longdouble)
    mean = np.cumsum(v)[-1] / len(v)
    return float(mean + np.cumsum(v - mean)[-1] / len(v))


def total(v: NDArray[np.float64]) -> float:
    """The sum of all values, added up as sum() in R does, for the same reason."""
    return float(np.cumsum(v.ravel(order="F").astype(np.longdouble))[-1])


def scaled(x: NDArray[np.float64], standardize: bool) -> NDArray[np.float64]:
    """Each column centred, and given the same spread unless told otherwise.

    Divided by the largest value first, so that very large and very small numbers survive squaring. Constants become
    exact zeros.
    """
    out = np.zeros_like(x)
    for j, v in enumerate(x.T):
        if v.min() == v.max():
            continue
        largest = np.abs(v).max()
        v = v / largest
        v = v - _mean(v)
        out[:, j] = v / np.sqrt(_mean(v**2)) if standardize else v * largest
    return out


def sums(values: NDArray[np.float64], labels: NDArray[np.integer], k: int) -> NDArray[np.float64]:
    """The total of each column in each region."""
    return np.column_stack([np.bincount(labels, column, k) for column in values.T])


def variation(z: NDArray[np.float64], labels: NDArray[np.integer], k: int) -> NDArray[np.float64]:
    """Variation left inside each region, in percent of all of it. `z` is centred."""
    largest = np.abs(z).max()
    if largest == 0:
        return np.full(k, np.nan)
    z = z / largest
    size = np.bincount(labels, minlength=k)
    left = sums(z**2, labels, k).sum(1) - (sums(z, labels, k) ** 2).sum(1) / size
    return 100 * np.maximum(left, 0) / (z**2).sum()


def _codes(labels: Any, n: int) -> tuple[NDArray[np.int64], int]:
    labels = np.asarray(labels)
    if labels.shape != (n,):
        raise GeoseamError(f"labels must have one region for each of the {count(n, 'place')}.")
    codes, found = pd.factorize(labels)
    if (codes < 0).any():
        raise GeoseamError("Some places have no region; leave them out first.")
    return codes, len(found)


def variance_explained(X: Any, labels: Any, standardize: bool = True) -> float:
    """How much of the variation in `X` a set of regions explains, in percent.

    It is 0 for a single region and 100 if all places within each region are the same.

    Parameters
    ----------
    X : array
        One row per place, one column per variable. It need not be what the regions were made from: with a second
        measurement of the same places, this shows how well the regions hold up.
    labels : array
        The region of each place.
    standardize : bool
        Give every variable the same spread first.
    """
    X = matrix(X)
    if not np.isfinite(X).all():
        raise GeoseamError("X has missing or infinite values; fill them or leave those places out.")
    codes, k = _codes(labels, len(X))
    return float(100 - variation(scaled(X, flag(standardize, "standardize")), codes, k).sum())


def check(
    nb: Any,
    labels: Any,
    k: int | tuple[int, int] | None = None,
    weight: Any = None,
    min_size: float | None = None,
    max_size: float | None = None,
) -> list[str]:
    """What is wrong with a set of regions: an empty list if nothing is.

    Every region must be in one piece, and the number of regions and their sizes within the limits given. `nb` and the
    limits are as in :func:`regions`.
    """
    n = len(labels)
    index = pd.RangeIndex(n)
    codes, found = _codes(labels, n)
    pairs = pairs_from_nb(nb, index)
    bad = []
    if k is not None:
        low, high = region_range(k, n)
        if not low <= found <= high:
            bad.append(f"{found} regions where {k} were asked for")
    inside = pairs[codes[pairs[:, 0]] == codes[pairs[:, 1]]].astype(np.int32)
    if _core.pieces(n, inside[:, 0].copy(), inside[:, 1].copy()).max() + 1 != found:
        bad.append("a region is in more than one piece")
    size = np.bincount(codes, None if weight is None else place_weights(weight, index))
    min_size, max_size = limit(min_size, "min_size"), limit(max_size, "max_size")
    if min_size is not None and size.min() < min_size * (1 - 1e-9):
        bad.append(f"a region is under min_size: {size.min():g} against {min_size:g}")
    if max_size is not None and size.max() > max_size * (1 + 1e-9):
        bad.append(f"a region is over max_size: {size.max():g} against {max_size:g}")
    return bad
