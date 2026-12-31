"""From columns, shapes and options to a problem for the core, and its answer."""

from __future__ import annotations

import math
from dataclasses import dataclass
from functools import partial
from typing import Any

import numpy as np
import pandas as pd
import pyproj
from numpy.typing import NDArray

from . import _core
from ._arrays import place_weights, scaled, total, variation
from ._checks import (
    GeoseamError,
    NoDivision,
    choice,
    count,
    flag,
    k_text,
    limit,
    listed,
    new_seed,
    number,
    places,
    plain,
    region_range,
    tell,
    whole,
)
from ._neighbours import (
    Pairs,
    Shapes,
    border_lengths,
    check_islands,
    join_islands,
    locations,
    pairs_from_nb,
    pairs_from_polygons,
    pieces,
)
from ._seams import Guide, mark_pairs, warn_seams


@dataclass(frozen=True)
class Problem:
    """What to solve, without the places left out.

    It has every pair of neighbours, what a border on it adds to border complexity before seams, and which seams it lies
    on, so that compare_options() can change one part of it and solve again.
    """

    x: NDArray[np.float64]
    variables: list[Any]
    names: pd.Index  # of the places used
    used: NDArray[np.int64]  # their positions in the data
    total: int  # places in the data
    pairs: Pairs
    own_nb: bool  # neighbours were given, not worked out from the shapes
    border: NDArray[np.float64]
    marks: NDArray[np.bool_]
    seams: list[str]
    strength: NDArray[np.float64]
    never_cross: NDArray[np.bool_]
    islands: str
    k: tuple[int, int]
    weight: NDArray[np.float64] | None
    min_size: float | None
    max_size: float | None
    simplicity: float
    compactness: float
    at: NDArray[np.float64] | None  # where the places are
    standardize: bool
    effort: float
    seconds: float | None
    seed: int
    cores: int

    def prices(self) -> NDArray[np.float64]:
        """What a border on each pair takes off the score, in points: percent of all variation."""
        every = self.border.sum()
        if self.simplicity == 0 or every == 0:
            return np.zeros(len(self.border))
        preferred = ~self.never_cross
        strength = (self.strength[preferred] * self.marks[:, preferred]).max(axis=1, initial=0)
        return 100 * self.simplicity * self.border / every * (1 - strength)

    def core_values(self) -> tuple[NDArray[np.float64], float]:
        """The values for the core, and how many times the variation of the variables is in them.

        With `compactness` the location of each place goes in as further variables, spread so that `compactness` points of
        variation are lost for each percent of sprawl. The core counts in percent of everything it is given.
        """
        z = scaled(self.x, self.standardize)
        at = scaled(self.at, False) if self.compactness > 0 and self.at is not None else None
        if at is None or not at.any():
            return z, 1.0
        varies = bool(z.any())
        if varies:
            z = z / np.abs(z).max()
        at = at / np.abs(at).max()
        spread = total(z**2) if varies else 1.0
        return np.column_stack([z, at * np.sqrt(self.compactness * spread / total(at**2))]), self.compactness + varies


@dataclass(frozen=True)
class Answer:
    labels: NDArray[np.int32]  # from 0, in order of first appearance
    k: int
    variance_explained: float
    border_complexity: float
    sprawl: float
    along_seams: float
    cost: float


def new_problem(
    *,
    x: NDArray[np.float64],
    variables: list[Any],
    index: pd.Index,
    shapes: Shapes | None,
    at: NDArray[np.float64] | None,
    crs: pyproj.CRS | None,
    k: Any,
    weight: Any,
    weight_name: str,
    min_size: Any,
    max_size: Any,
    simplicity: Any,
    compactness: Any,
    border: Any,
    guides: list[Guide],
    nb: Any,
    corners: Any,
    islands: Any,
    na: Any,
    standardize: Any,
    effort: Any,
    seconds: Any,
    seed: Any,
    cores: Any,
) -> Problem:
    n = len(index)
    k = region_range(k, n)
    choice(border, "border", ("count", "length"))
    choice(islands, "islands", ("error", "link"))
    corners = flag(corners, "corners")
    if corners and nb is not None:
        raise GeoseamError(
            "corners says how to work out neighbours from the polygons, and nb already gives them. Leave one out."
        )
    choice(na, "na", ("error", "omit"))
    min_size, max_size = limit(min_size, "min_size"), limit(max_size, "max_size")
    if min_size is not None and max_size is not None and min_size > max_size:
        raise GeoseamError(f"min_size ({plain(min_size)}) is above max_size ({plain(max_size)}).")
    simplicity = number(simplicity, "simplicity", least=0)
    compactness = number(compactness, "compactness", least=0)
    effort = number(effort, "effort", above=0)
    seconds = None if seconds is None else number(seconds, "seconds", above=0)
    cores = min(whole(cores, "cores", least=1), 1024)
    standardize = flag(standardize, "standardize")
    seed = new_seed(seed)
    if weight is not None:
        weight = place_weights(weight, index)
    never = np.array([g.never_cross for g in guides], bool)
    if simplicity == 0 and not never.all():
        raise GeoseamError(
            "seams do nothing with simplicity=0. A seam makes an exception to keeping borders simple, and at 0 they are "
            "not kept simple. Leave simplicity at its default of 0.4 or give another value above 0, or use "
            "never_cross=True to forbid crossing the seam."
        )

    used = _complete_places(x, variables, weight, weight_name, guides, na, index)
    names, m = index[used], len(used)
    k = region_range(k, m)
    everything = shapes
    if shapes is not None:
        shapes = shapes[used]
        at = locations(shapes, crs)
    elif at is not None:
        at = at[used]
    if compactness > 0 and at is None:
        raise GeoseamError(
            "compactness needs to know where the places are: "
            + ("some have an empty geometry." if shapes is not None else "give their geometry, or `xy` in regions().")
        )
    if nb is not None:
        pairs = pairs_from_nb(nb, index)
        now = np.full(n, -1)
        now[used] = np.arange(m)
        pairs = now[pairs]
        pairs = pairs[(pairs >= 0).all(axis=1)]
    elif shapes is not None:
        pairs = pairs_from_polygons(shapes, corners)
    else:
        raise GeoseamError(
            "Without geometry, nb must say which places are neighbours. It takes a libpysal Graph, or a list with the "
            "positions of the neighbours of each place."
        )
    if islands == "error":
        guessed = nb is None and shapes is not None and not corners
        check_islands(pairs, names, partial(pairs_from_polygons, shapes, True) if guessed else None)
    was_apart = pieces(m, pairs).max() > 0

    guides = [g if g.area is None else Guide(g.name, g.strength, g.never_cross, g.from_layer, g.area[used]) for g in guides]
    marks = mark_pairs(guides, pairs, shapes)
    if islands == "link":
        barred = [g for g in guides if g.never_cross]
        links = join_islands(
            pairs,
            marks[:, never].any(axis=1),
            [g.area for g in barred if g.area is not None],
            [g.wall for g in barred if g.wall is not None],
            shapes,
            everything,
            names,
            longlat=crs is not None and crs.is_geographic,
        )
        marks = np.vstack([marks, mark_pairs(guides, links, shapes)])
        pairs = np.vstack([pairs, links])
        _tell_links(links, pieces(m, pairs), names, bool(never.any()))
        order = np.lexsort([pairs[:, 1], pairs[:, 0]])
        pairs, marks = pairs[order], marks[order]
    # A seam that kept pieces of the map apart does something, also when no pair of neighbours is on it.
    warn_seams(guides, marks, was_apart & never)
    return Problem(
        x=x[used],
        variables=variables,
        names=names,
        used=used,
        total=n,
        pairs=pairs,
        own_nb=nb is not None,
        border=border_lengths(pairs, shapes, crs) if border == "length" else np.ones(len(pairs)),
        marks=marks,
        seams=[g.name for g in guides],
        strength=np.array([g.strength for g in guides], float),
        never_cross=never,
        islands=islands,
        k=k,
        weight=None if weight is None else weight[used],
        min_size=min_size,
        max_size=max_size,
        simplicity=simplicity,
        compactness=compactness,
        at=at,
        standardize=standardize,
        effort=effort,
        seconds=seconds,
        seed=seed,
        cores=cores,
    )


def _complete_places(
    x: NDArray[np.float64],
    variables: list[Any],
    weight: NDArray[np.float64] | None,
    weight_name: str,
    guides: list[Guide],
    na: str,
    index: pd.Index,
) -> NDArray[np.int64]:
    """The places with nothing missing in the variables, the weight or a seam that is a column."""
    infinite = np.isinf(x).any(axis=0)
    if infinite.any():
        bad = [v for v, wrong in zip(variables, infinite, strict=True) if wrong]
        raise GeoseamError(f"There are infinite values in {listed(bad)}.")
    gaps = dict(zip(variables, np.isnan(x).T, strict=True))
    if weight is not None:
        gaps[weight_name] = gaps.get(weight_name, False) | np.isnan(weight)
    for g in guides:
        if g.area is not None:
            gaps[g.name] = gaps.get(g.name, False) | (g.area < 0)
    gone = np.logical_or.reduce(list(gaps.values()))
    if gone.any() and na == "error":
        columns = [name for name, gap in gaps.items() if gap.any()]
        raise GeoseamError(
            f"Values are missing in {listed(columns)}, for {count(int(gone.sum()), 'place')}. Look at {places(index[gone])}. "
            "Fill them, or use na='omit' to leave those places out."
        )
    if gone.all():
        raise GeoseamError("Every place has a missing value.")
    return np.flatnonzero(~gone)


def _tell_links(links: Pairs, piece: NDArray[np.int32], names: pd.Index, never: bool) -> None:
    """Say which places were linked, and which pieces of the map are still apart."""
    said = []
    if len(links):
        side = " on the same side of the seams that are never crossed" if never else ""
        joined = listed(f"{names[a]} to {names[b]}" for a, b in links)
        said.append(f"Joined separate pieces of the map to the nearest place{side}: {joined}.")
    apart = names[piece != np.bincount(piece).argmax()]
    if len(apart):
        said.append(f"Not joined, because every link would cross a seam that is never crossed: {places(apart)}.")
    if said:
        tell(" ".join(said))


def solve(p: Problem, quiet: bool = False) -> Answer:
    values, whole_of = p.core_values()
    free = ~p.marks[:, p.never_cross].any(axis=1)
    pairs = p.pairs[free]
    _check_areas(p, pairs, quiet)
    a, b = pairs.astype(np.int32).T
    got = _core.solve(
        x=values,
        start=a.copy(),
        end=b.copy(),
        price=p.prices()[free] / whole_of,
        weight=np.empty(0) if p.weight is None else p.weight,
        lower=-np.inf if p.min_size is None else p.min_size,
        upper=np.inf if p.max_size is None else p.max_size,
        k_min=p.k[0],
        k_max=p.k[1],
        seed=p.seed,
        effort=p.effort,
        seconds=p.seconds or 0.0,
        cores=p.cores,
    )
    if got["status"] == "impossible":
        raise NoDivision(f"No division into {k_text(p.k)} regions can meet these conditions: {got['reason']}.")
    if got["status"] == "not_found":
        limits = [name for name in ("min_size", "max_size") if getattr(p, name) is not None]
        raise NoDivision(
            f"No division into {k_text(p.k)} regions was found. "
            + ("The search met none that keeps to the limits on size, and there may be none. " if limits else "")
            + "Raise effort"
            + (f", or loosen {' and '.join(limits)}." if limits else ".")
        )
    if got["status"] != "ok":
        raise GeoseamError(f"The solver refused the data: {got['reason']}.")
    labels = got["labels"]
    cut = labels[p.pairs[:, 0]] != labels[p.pairs[:, 1]]
    on = p.marks.any(axis=1)
    length = p.border[cut].sum()
    return Answer(
        labels=labels,
        k=got["k"],
        # missing with variables that do not vary: there is nothing to explain
        variance_explained=float(100 - variation(scaled(p.x, p.standardize), labels, got["k"]).sum()),
        border_complexity=float(100 * length / p.border.sum()) if len(cut) else 0.0,
        sprawl=np.nan if p.at is None else float(variation(scaled(p.at, False), labels, got["k"]).sum()),
        along_seams=float(100 * p.border[cut & on].sum() / length) if p.seams and length > 0 else np.nan,
        cost=got["cost"] * whole_of,
    )


def tell_small(answer: Answer, p: Problem, first: int) -> None:
    """Name regions below a tenth of the average size, and without a weight those of one place if the average is 4 or more.

    Not if min_size was given: any value, also 0, is a decision. A region that is all of a piece cut off by never_cross
    could not be larger, and is not named. `first` is the number of the first region in what the user gets.
    """
    if p.min_size is not None:
        return
    size = np.bincount(answer.labels)
    held = np.bincount(answer.labels, p.weight)
    average = float(held.mean())
    alone = (held == 1) & (p.weight is None and average >= 4)
    small = np.flatnonzero((held < average / 10) | alone)
    if len(small) and p.never_cross.any():
        piece = pieces(len(p.used), p.pairs[~p.marks[:, p.never_cross].any(axis=1)])
        within = np.array([piece[np.argmax(answer.labels == r)] for r in small])
        small = small[size[small] < np.bincount(piece)[within]]
    if not len(small):
        return
    small = small[np.argsort(held[small], kind="stable")]
    named = ", ".join(
        f"{r + first} ({count(int(held[r]), 'place') if p.weight is None else plain(held[r]) + ' in weight'})"
        for r in small[:3]
    )
    more = f" and {len(small) - 3} more" if len(small) > 3 else ""
    quarter = math.ceil(average / 4) if p.weight is None else float(f"{average / 4:.2g}")
    tell(
        f"{len(small)} of the {answer.k} regions {'is' if len(small) == 1 else 'are'} very small, against an average of "
        f"{plain(float(f'{average:.3g}'))}: {named}{more}. Give a min_size to prevent that. min_size="
        f"{plain(quarter).replace(',', '_')} is a quarter of the average; min_size=0 allows small regions without this warning."
    )


def _check_areas(p: Problem, pairs: Pairs, quiet: bool) -> None:
    """What never_cross leaves of the map: too many areas, or one that is too small, is an error."""
    piece = pieces(len(p.used), pairs)
    many = int(piece.max()) + 1
    size = np.bincount(piece)
    held = np.bincount(piece, p.weight)
    unit = (lambda v: count(int(v), "place")) if p.weight is None else (lambda v: f"{plain(v)} in weight")

    def smallest(some: NDArray[np.int64], most: int = 3) -> str:
        some = some[np.argsort(held[some], kind="stable")]
        said = "; ".join(f"{places(p.names[piece == i])} ({unit(held[i])})" for i in some[:most])
        return said + (f"; and {len(some) - most} more" if len(some) > most else "")

    alone = p.names[size[piece] == 1]
    link = (
        " islands='link' joins a piece to the nearest place on its own side of the seam, if there is one."
        if p.islands == "error"
        else ""
    )
    if many > p.k[1]:
        raise NoDivision(
            f"never_cross leaves the map in {many} separate areas, more than the {count(p.k[1], 'region')} allowed by k. "
            + (
                f"Look at {places(alone)}, cut off from every neighbour."
                if len(alone)
                else f"The smallest: {smallest(np.arange(many))}."
            )
            + f" Every area needs at least one region: raise k to {many} or more, or give the seam a strength instead."
            + link
        )
    least = p.min_size or 0
    small = np.flatnonzero(held < least * (1 - 5e-10))
    if len(small) and many > 1:
        left_out = p.total - len(p.used)
        raise NoDivision(
            f"never_cross leaves {count(len(small), 'separate piece')} of the map below the min_size of {plain(least)}. "
            f"Too small: {smallest(small)}. Lower min_size to {plain(float(held.min()))} or less, leave these places out, "
            f"or give the seam a strength instead.{link}"
            + (
                f" {count(left_out, 'place')} with missing values {'was' if left_out == 1 else 'were'} left out; filling "
                "the values may close the gap."
                if left_out
                else ""
            )
        )
    if len(alone) and many > 1 and not quiet:
        tell(f"never_cross cuts {places(alone)} off from every neighbour.")
