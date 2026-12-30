"""The two ways in, geoseam() and regions(), and what the first returns."""

from __future__ import annotations

import time
from collections.abc import Hashable, Sequence
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Any, Literal

import geopandas as gpd
import numpy as np
import pandas as pd
import pyproj
import shapely
from numpy.typing import ArrayLike, NDArray

from ._arrays import matrix, named_column, scaled, sums, variables, variation
from ._checks import GeoseamError, NoDivision, listed, plain
from ._neighbours import Shapes, valid_shapes
from ._problem import Answer, Problem, new_problem, solve, tell_small
from ._seams import Seam, read_seams
from ._stability import Stability, moved, stability

if TYPE_CHECKING:
    from matplotlib.axes import Axes


def geoseam(
    data: pd.DataFrame,
    columns: Hashable | Sequence[Hashable],
    k: int | tuple[int, int],
    *,
    weight: Hashable | ArrayLike | None = None,
    min_size: float | None = None,
    max_size: float | None = None,
    compactness: float = 0.4,
    border: Literal["count", "length"] = "count",
    seams: Seam | Sequence[Seam] | None = None,
    nb: Any = None,
    corners: bool = False,
    islands: Literal["error", "link"] = "error",
    na: Literal["error", "omit"] = "error",
    standardize: bool = True,
    effort: float = 1,
    seconds: float | None = None,
    seed: int | np.random.Generator | None = None,
    cores: int = 2,
) -> Fit:
    """Divide a map into connected regions of similar places.

    Groups the rows of a GeoDataFrame, such as counties or census tracts, into `k` connected regions that are as alike
    inside as possible on the variables you choose. The data is not changed.

    Parameters
    ----------
    data : GeoDataFrame or DataFrame
        One row per place. A DataFrame without geometry needs `nb`.
    columns : name or list of names
        The variables to compare places on. They must be numeric. Geometry columns are passed over.
    k : int or (int, int)
        The number of regions, or the fewest and the most.
    weight : name, array or Series, optional
        A column such as population, in whose units `min_size` and `max_size` are given. Without it they count places. It
        has no part in the comparison of places. A Series is matched by its index, an array goes by position.
    min_size, max_size : float, optional
        The least and most a region may hold. Without a `min_size` a warning names regions of a single
        place or below a tenth of the average; `min_size=0` allows them without it.
    compactness : float
        The price of borders, in points of variance explained for each percent of all borders that is cut. 0 looks only at
        how alike places are. The default of 0.4 is a starting point. See Notes.
    border : {"count", "length"}
        Price every pair of neighbours alike, or in proportion to the border they share.
    seams : seam or list of seams, optional
        Where borders should preferably run. See :func:`seam`.
    nb : optional
        The neighbours of each place, if not those worked out from the polygons: a libpysal Graph or W, a dict, a list with
        the neighbours of each place, an array of pairs of positions, a square array or a SciPy sparse matrix. Names in a
        Graph, W or dict are matched to the index of `data`; if they are not in it, they are taken as positions.
    corners : bool
        Count places that touch only at a corner as neighbours too. A region can then hang together at a single point.
    islands : {"error", "link"}
        What to do when the map is in separate pieces: stop and name the places, or join each piece to the nearest place.
        With a seam that is never crossed, that is the nearest place on its own side.
    na : {"error", "omit"}
        What to do about missing values: stop, or leave those places out. They then have no region.
    standardize : bool
        Give every variable the same spread first.
    effort : float
        How much work to put into the search. See Notes.
    seconds : float, optional
        Search for this long instead.
    seed : int or numpy.random.Generator, optional
        Decides the random choices. By default a new one each time, kept in the `seed` of the result.
    cores : int
        The number of processor cores to use. With `effort` it changes how long the search takes and not the regions.

    Returns
    -------
    Fit
        With `labels`, `regions`, `summary`, `seams`, `compare_options()` and `plot()`.

    Raises
    ------
    GeoseamError
        If something is wrong with what was given. It is a ValueError.
    NoDivision
        If no division meets the conditions, or none was found. It is a GeoseamError.

    Notes
    -----
    The search looks for the division that explains the most variation, less the price of its borders. Variance explained
    runs from 0, for one region, to 100, for every place on its own.

    **The price of borders.** Asked only for places that are alike, the search winds a border around single places to gain
    a sliver of similarity. So each border has a price, set by `compactness`. At the default of 0.4, another one percent of
    all pairs of neighbours is split only if that explains at least 0.4 points more of the variation. With 0 only
    similarity counts, and higher values give simpler shapes. The default is a judgement, not a derived or best value: a
    starting point that gave readable maps in our trials. Try a few values and look at the maps; `fit.compare_options()`
    shows what the price costs in variance explained.

    **Which division you get.** The search is random, and longer searches find slightly better answers. It stops after a
    fixed amount of work, so the same seed and `effort` give the same regions on the same installation, however busy the
    computer is. With `seconds` it stops by the clock instead, and answers can vary. With `effort=1`
    and two cores a search takes about 0.5 seconds for 100 places, 2.2 for 500, 3.1 for 1,000 and 6.9 for 3,000, measured
    with the R package, which has the same solver, on an Apple M4 Pro. Lower it while exploring.
    Other threads go on during the search, and Ctrl-C stops it.

    **A caution.** Some division always comes out, also from data without any regions in it. A high share of variance
    explained does not show that the regions are real.

    Neighbours are places whose polygons share an edge. With `corners=True`, touching at a point is enough. For longitude
    and latitude this is worked out on the coordinates as they stand, so places that meet only across the antimeridian are
    not neighbours. Give `nb` if that matters.

    Examples
    --------
    >>> import geopandas as gpd, numpy as np, shapely
    >>> import geoseam
    >>> squares = [shapely.box(x, y, x + 1, y + 1) for y in range(4) for x in range(5)]
    >>> places = gpd.GeoDataFrame({"income": np.arange(20) % 5}, geometry=squares)
    >>> fit = geoseam.geoseam(places, "income", k=2, effort=0.1, seed=1)
    >>> sorted(fit.labels.value_counts())
    [8, 12]
    """
    if not isinstance(data, pd.DataFrame):
        raise GeoseamError(f"data must be a GeoDataFrame or a DataFrame, not {type(data).__name__}.")
    if len(data) == 0:
        raise GeoseamError("data has no rows.")
    names, x = variables(data, columns)
    geometry = _geometry_of(data)
    taken = [c for c in names if c in ("region", "places", "size", "variation") or (geometry and c == geometry.name)]
    if taken:
        raise GeoseamError(
            f"The table of regions has a column of its own called {listed(repr(c) for c in taken)}. Rename the variable, for "
            f"instance with data.rename(columns={{{taken[0]!r}: 'my_{taken[0]}'}})."
        )
    weight_name = weight if isinstance(weight, str) else "weight"
    if weight is not None:
        weight = named_column(data, weight, "the weight")
    shapes, crs = (geometry.flat, geometry.crs) if geometry else (None, None)
    problem = new_problem(
        x=x,
        variables=names,
        index=data.index,
        shapes=shapes,
        crs=crs,
        k=k,
        weight=weight,
        weight_name=weight_name,
        min_size=min_size,
        max_size=max_size,
        compactness=compactness,
        border=border,
        guides=read_seams(seams, data, data.index, shapes, crs),
        nb=nb,
        corners=corners,
        islands=islands,
        na=na,
        standardize=standardize,
        effort=effort,
        seconds=seconds,
        seed=seed,
        cores=cores,
    )
    start = time.monotonic()
    answer = solve(problem)
    took = time.monotonic() - start
    tell_small(answer, problem, first=1)
    return Fit(problem, answer, data.index.copy(), geometry, took)


def regions(
    X: ArrayLike,
    nb: Any,
    k: int | tuple[int, int],
    *,
    weight: ArrayLike | None = None,
    min_size: float | None = None,
    max_size: float | None = None,
    compactness: float = 0.4,
    seams: Seam | Sequence[Seam] | None = None,
    na: Literal["error", "omit"] = "error",
    standardize: bool = True,
    effort: float = 1,
    seconds: float | None = None,
    seed: int | np.random.Generator | None = None,
    cores: int = 2,
) -> NDArray[np.int64]:
    """The same as :func:`geoseam`, for arrays without a map.

    Parameters
    ----------
    X : array
        One row per place, one column per variable.
    nb
        The neighbours of each place, by position. All the forms :func:`geoseam` takes.
    k, weight, min_size, max_size, compactness, seams, na, standardize, effort, seconds, seed, cores
        As in :func:`geoseam`. A seam is an array with a value for each place.

    Returns
    -------
    array of int
        The region of each place, from 0 to k - 1 in order of first appearance, and -1 for places left out by
        `na="omit"`.

    Examples
    --------
    >>> import geoseam
    >>> geoseam.regions([1, 1, 1, 5, 5], [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4), (1, 4)], k=2, effort=0.1, seed=1)
    array([0, 0, 0, 1, 1])
    """
    x = matrix(X)
    index = pd.RangeIndex(len(x))
    if nb is None:
        raise GeoseamError("nb must say which places are neighbours.")
    problem = new_problem(
        x=x,
        variables=[f"column {j}" for j in range(x.shape[1])],
        index=index,
        shapes=None,
        crs=None,
        k=k,
        weight=weight,
        weight_name="weight",
        min_size=min_size,
        max_size=max_size,
        compactness=compactness,
        border="count",
        guides=read_seams(seams, None, index, None, None),
        nb=nb,
        corners=False,
        islands="error",
        na=na,
        standardize=standardize,
        effort=effort,
        seconds=seconds,
        seed=seed,
        cores=cores,
    )
    answer = solve(problem)
    tell_small(answer, problem, first=0)
    return _spread(answer, problem)


def _spread(answer: Answer, problem: Problem) -> NDArray[np.int64]:
    """Regions of all places, -1 for those left out."""
    out = np.full(problem.total, -1, np.int64)
    out[problem.used] = answer.labels
    return out


@dataclass(frozen=True)
class _Geometry:
    """The geometry column as it was, so that later changes to the data do not reach the fit."""

    name: Hashable
    shapes: Shapes
    crs: pyproj.CRS | None

    @property
    def flat(self) -> Shapes:
        return shapely.force_2d(self.shapes)


def _geometry_of(data: pd.DataFrame) -> _Geometry | None:
    name = getattr(data, "active_geometry_name", None)
    if name is None:
        return None
    return _Geometry(name, np.array(data.geometry.array, dtype=object), data.geometry.crs)


class Fit:
    """Regions made by :func:`geoseam`. Every table is a new one, and can be changed freely."""

    def __init__(self, problem: Problem, answer: Answer, index: pd.Index, geometry: _Geometry | None, took: float) -> None:
        self._problem, self._answer, self._index, self._geometry = problem, answer, index, geometry
        self._took = took  # seconds the search took
        self._regions: pd.DataFrame | None = None

    @property
    def labels(self) -> pd.Series:
        """The region of each place: a categorical Series with the index of the data.

        Regions count from 1 in order of first appearance. Places that were left out have none.
        """
        codes = _spread(self._answer, self._problem)
        return pd.Series(pd.Categorical.from_codes(codes, self._categories()), index=self._index, name="region")

    @property
    def regions(self) -> pd.DataFrame:
        """One row per region, as a GeoDataFrame if the data was one.

        `places` is the number of places, and `size` the total of `weight`, or the number of places again. `variation` is
        what is left inside the region, in percent of all variation; with the variance explained these add up to 100. Then
        come the mean of each variable, in its own units, and the outline of the region.
        """
        if self._regions is None:
            self._regions = self._table()
        return self._regions.copy()

    @property
    def summary(self) -> pd.DataFrame:
        """One row for the whole fit, so that several can be put together with `pandas.concat`.

        `k` is the number of regions and `variance_explained` is in percent. `borders_cut` is the percent of all borders
        between neighbours that separate regions, by count or by length as chosen in `border`, and `along_seams` the
        percent of those that lie on a seam.
        """
        names = ["k", "variance_explained", "borders_cut", "along_seams"]
        return pd.DataFrame({name: [getattr(self._answer, name)] for name in names})

    @property
    def seams(self) -> pd.DataFrame:
        """One row per seam: how many `pairs` of neighbours it separates, and how many are `used` as borders."""
        p, labels = self._problem, self._answer.labels
        cut = labels[p.pairs[:, 0]] != labels[p.pairs[:, 1]]
        return pd.DataFrame(
            {"seam": pd.Series(p.seams, dtype=object), "pairs": p.marks.sum(axis=0), "used": p.marks[cut].sum(axis=0)}
        )

    @property
    def seed(self) -> int:
        """The seed used. Give it to :func:`geoseam` with the same options to get the same regions."""
        return self._problem.seed

    def compare_options(self) -> pd.DataFrame:
        """What each option costs.

        Makes the regions again without each of the options used, one at a time. Every row is a new search of the same
        length and seed. Differences between searches are partly chance, and with a low `effort` that chance can be larger
        than the cost of an option.

        Returns
        -------
        DataFrame
            The first row is the fit itself, and each row after it is the fit without one option.

            - `without`: the option left out: `compactness` (with the seams that depend on it), a seam, `min_size` or
              `max_size`.
            - `k`: the number of regions.
            - `variance_explained`, in percent, and `gain`, the points gained by leaving the option out.
            - `borders_cut`, in percent.
            - `moved`: the percent of places whose region is another one, after matching regions by the places they share.

            Values are missing where no regions were found without the option.
        """
        p, here = self._problem, self._answer
        answers: dict[str, Answer | None] = {"nothing": here}
        for name, other in _without_each_option(p).items():
            try:
                answers[name] = solve(other, quiet=True)
            except NoDivision:
                answers[name] = None
        found = list(answers.values())
        explained = np.array([np.nan if a is None else a.variance_explained for a in found])
        return pd.DataFrame(
            {
                "without": pd.Series(list(answers), dtype=object),
                "k": pd.array([None if a is None else a.k for a in found], dtype="Int64"),
                "variance_explained": explained,
                "gain": explained - explained[0],
                "borders_cut": [np.nan if a is None else a.borders_cut for a in found],
                "moved": [np.nan if a is None else moved(here.labels, a.labels) for a in found],
            }
        )

    def stability(
        self,
        noise: float | pd.DataFrame | ArrayLike = 0.25,
        times: int = 50,
        *,
        effort: float | None = None,
        seed: int | np.random.Generator | None = None,
        cores: int | None = None,
        progress: bool = True,
    ) -> Stability:
        """How settled each border and each place is.

        Draws the regions again many times, each time with a little noise added to the data, and counts how often every
        border comes back and every place stays in its region. The regions of the fit and your data stay as they are.

        **This takes a while.** Every redraw is a full search, so 50 redraws take about 50 times as long as the fit did:
        under a minute for 200 places, several minutes for 3,000. A warning says how long to expect when it is more than
        half a minute, and a line on the screen shows the time left. To make it shorter, lower `times` or `effort`, or give
        more `cores`. It can be interrupted at any time, but then nothing is returned.

        Parameters
        ----------
        noise : float, or DataFrame or array of standard errors
            How much noise to add. One number is a share of the spread of each variable: 0.25 adds noise with a quarter of
            its standard deviation. Or the standard error of every value: a DataFrame with a column for each variable, with
            the variable's name, matched by its index, or an array with the variables in their order. A margin of error
            from the American Community Survey is 1.645 standard errors.
        times : int
            How many redraws. With 50, a share near 50 percent is uncertain by about 14 points either way, and with 200 by
            about 7.
        effort, cores
            As in :func:`geoseam`. By default those of the fit. A lower `effort` is quicker, and then some changes come from
            the search and not from the noise; `noise=0` shows how many.
        seed : int or numpy Generator, optional
            Decides the noise and the searches.
        progress : bool
            Show how far it is? It appears after two seconds, on the error stream.

        Returns
        -------
        Stability
            With the tables `places`, `borders` and `summary`, and `plot()`.

        Notes
        -----
        A share is the percent of redraws at the noise you chose, and not the chance that a border is right. More noise
        makes everything look less settled, so `noise` matters more than any other option here. The default is a judgement;
        if your data come with standard errors, give those instead.

        All options of the fit are used again. The number of regions is kept at the one the fit has, also if `k` was a
        range. The regions of each redraw are matched to those of the fit by the places they share, the largest overlaps
        first.
        """
        return stability(self, self._took, noise, times, effort, seed, cores, progress)

    def plot(self, **kwargs: Any) -> Axes:
        """Draw the regions. Needs matplotlib; anything given is passed on to `GeoDataFrame.plot`."""
        if self._geometry is None:
            raise GeoseamError("There is nothing to draw: the data has no geometry.")
        frame = gpd.GeoDataFrame({"region": self.labels.array}, geometry=self._geometry.shapes, crs=self._geometry.crs)
        # A ring of twenty colours, so that regions with near numbers differ. Places without a region stay grey.
        defaults = {"cmap": "tab20", "edgecolor": "white", "linewidth": 0.2}
        if frame["region"].isna().any():
            defaults["missing_kwds"] = {"color": "lightgrey"}
        return frame.plot(column="region", **(defaults | kwargs))

    def __repr__(self) -> str:
        p, a = self._problem, self._answer
        along = "" if np.isnan(a.along_seams) else f", {_percent(a.along_seams)} of them along seams"
        lines = [
            f"<geoseam> {a.k} regions from {len(p.used):,} places",
            f"Variables: {', '.join(str(v) for v in p.variables)}",
            f"Variance explained: {_percent(a.variance_explained)}",
            f"Borders cut: {_percent(a.borders_cut)}{along}",
        ]
        for j, row in enumerate(self.seams.itertuples()):
            how = "never crossed" if p.never_cross[j] else f"strength {plain(p.strength[j])}"
            used = f", {_percent(100 * row.used / row.pairs)} of them used" if row.pairs else ""
            lines.append(f"Seam {row.seam}: {how}, on {row.pairs:,} of {len(p.pairs):,} pairs of neighbours{used}")
        if p.min_size is not None or p.max_size is not None:
            size = np.bincount(a.labels, p.weight)
            lines.append(f"Region sizes: {plain(float(size.min()))} to {plain(float(size.max()))}")
        if len(p.used) < p.total:
            lines.append(f"Left out for missing values: {p.total - len(p.used):,} places")
        length = f"effort {p.effort:g}" if p.seconds is None else f"{p.seconds:g} seconds"
        return "\n".join([*lines, f"Search: {length}, seed {p.seed}"])

    def _categories(self) -> NDArray[np.int64]:
        return np.arange(1, self._answer.k + 1)

    def _table(self) -> pd.DataFrame:
        p, labels, k = self._problem, self._answer.labels, self._answer.k
        size = np.bincount(labels, minlength=k)
        table = pd.DataFrame(
            {
                "places": size,
                "size": np.bincount(labels, p.weight, k).astype(float),
                "variation": variation(scaled(p.x, p.standardize), labels, k),
            },
            index=pd.CategoricalIndex(self._categories(), name="region"),
        )
        means = pd.DataFrame(
            sums(p.x, labels, k) / size[:, None], index=table.index, columns=pd.Index(p.variables, tupleize_cols=False)
        )
        table = pd.concat([table, means], axis=1)
        if self._geometry is None:
            return table
        shapes = self._geometry.shapes[p.used]
        with valid_shapes("The outlines of the regions could not be made."):
            outlines = [shapely.union_all(shapes[labels == r]) for r in range(k)]
        name = self._geometry.name
        table[name] = gpd.GeoSeries(outlines, index=table.index, crs=self._geometry.crs)
        return gpd.GeoDataFrame(table, geometry=name)


def _percent(v: float) -> str:
    return "not defined" if np.isnan(v) else f"{v:.1f}%"


def _without_each_option(p: Problem) -> dict[str, Problem]:
    def keep(some: NDArray[np.bool_], **changes: Any) -> Problem:
        return replace(
            p,
            marks=p.marks[:, some],
            strength=p.strength[some],
            never_cross=p.never_cross[some],
            seams=[s for s, kept in zip(p.seams, some, strict=True) if kept],
            **changes,
        )

    others = {}
    if p.compactness > 0:
        others["compactness"] = keep(p.never_cross, compactness=0)
    for j, name in enumerate(p.seams):
        others[f"seam {name}"] = keep(np.arange(len(p.seams)) != j)
    if p.min_size is not None:
        others["min_size"] = replace(p, min_size=None)
    if p.max_size is not None:
        others["max_size"] = replace(p, max_size=None)
    return others
