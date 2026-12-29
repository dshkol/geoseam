"""Errors, warnings and the checks of single arguments."""

from __future__ import annotations

import math
import os
import warnings
from collections.abc import Iterable, Sequence
from numbers import Integral, Real
from typing import Any

import numpy as np

_HERE = os.path.dirname(__file__)


class GeoseamError(ValueError):
    """Something is wrong with what was given."""


class NoDivision(GeoseamError):
    """No division into regions meets the conditions, or none was found."""


class GeoseamWarning(UserWarning):
    """Something worth knowing about how the data was read."""


def tell(message: str) -> None:
    """Warn, and point at the line that called the package."""
    warnings.warn(message, GeoseamWarning, skip_file_prefixes=(_HERE,))


def listed(names: Iterable[Any], most: int = 6) -> str:
    """The first few names, and how many more there are."""
    names = list(names)
    more = len(names) - most
    return ", ".join(str(n) for n in names[:most]) + (f" and {more} more" if more > 0 else "")


def places(names: Iterable[Any], most: int = 6) -> str:
    names = list(names)
    return ("place " if len(names) == 1 else "places ") + listed(names, most)


def count(n: int, word: str) -> str:
    return f"{n:,} {word}{'' if n == 1 else 's'}"


def plain(v: float) -> str:
    """A number for a message: thousands marked, no exponent, seven digits."""
    v = float(f"{v:.7g}")
    return f"{v:,.0f}" if v == round(v) else f"{v:,}"


def number(x: Any, arg: str, *, above: float | None = None, least: float | None = None) -> float:
    ok = isinstance(x, Real) and not isinstance(x, bool) and math.isfinite(x)
    if ok and above is not None:
        ok = x > above
    if ok and least is not None:
        ok = x >= least
    if not ok:
        want = f" above {above:g}" if above is not None else f" of {least:g} or more" if least is not None else ""
        raise GeoseamError(f"{arg} must be one number{want}, not {x!r}.")
    return float(x)


def whole(x: Any, arg: str, *, least: int) -> int:
    v = number(x, arg, least=least)
    if v != round(v):
        raise GeoseamError(f"{arg} must be a whole number, not {x!r}.")
    return int(v)


def limit(x: Any, arg: str) -> float | None:
    return None if x is None else number(x, arg, least=0)


def flag(x: Any, arg: str) -> bool:
    if not isinstance(x, (bool, np.bool_)):
        raise GeoseamError(f"{arg} must be True or False, not {x!r}.")
    return bool(x)


def choice(x: Any, arg: str, options: Sequence[str]) -> str:
    if not isinstance(x, str) or x not in options:
        raise GeoseamError(f"{arg} must be {' or '.join(repr(o) for o in options)}, not {x!r}.")
    return x


def region_range(k: Any, n: int) -> tuple[int, int]:
    """`k` as (fewest, most), possible for n places."""
    ends = list(k) if isinstance(k, (tuple, list, np.ndarray)) else [k]
    whole = all(isinstance(v, Real) and not isinstance(v, bool) and math.isfinite(v) and v == math.floor(v) for v in ends)
    if len(ends) not in (1, 2) or not whole:
        raise GeoseamError(f"k must be a whole number of regions, or (fewest, most), not {k!r}.")
    low, high = int(ends[0]), int(ends[-1])
    if low > high:
        raise GeoseamError(f"k runs from {low} to {high}: give the fewest first.")
    if low < 1 or high > n:
        raise GeoseamError(f"k must be between 1 and {n:,}, the number of places, not {k_text((low, high))}.")
    return low, high


def k_text(k: tuple[int, int]) -> str:
    return str(k[0]) if k[0] == k[1] else f"{k[0]} to {k[1]}"


def new_seed(seed: Any) -> int:
    """The seed for the core. A new one is never taken from NumPy's old global generator."""
    if seed is None:
        seed = np.random.default_rng()
    if isinstance(seed, np.random.Generator):
        return int(seed.integers(1, 2**31))
    # The same bound as in R, so that every seed used here can be repeated there.
    if not isinstance(seed, Integral) or isinstance(seed, bool) or not 0 <= int(seed) <= 2**53:
        raise GeoseamError(f"seed must be a whole number from 0 to 2**53, a NumPy Generator or None, not {seed!r}.")
    return int(seed)
