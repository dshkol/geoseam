"""How settled each border and each place is: the regions drawn again many times, with noise added to the data."""

from __future__ import annotations

import sys
import time
from collections.abc import Iterator
from dataclasses import replace
from typing import TYPE_CHECKING, Any, Literal

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from numpy.typing import NDArray

from . import _core
from ._arrays import _mean, floats, is_number, one_per_place
from ._checks import GeoseamError, NoDivision, choice, count, flag, listed, new_seed, number, places, tell, whole
from ._neighbours import Pairs, Shapes, valid_shapes
from ._problem import Answer, Problem, solve

if TYPE_CHECKING:
    from matplotlib.axes import Axes

    from ._fit import Fit


class Stability:
    """What :meth:`Fit.stability` found. Every table is a new one, and can be changed freely.

    All shares are percents of redraws at the noise that was asked for. They are not the chance that a border is right.
    """

    def __init__(self, fit: Fit, held: NDArray[np.int64], split: NDArray[np.int64], times: int, noise: Any, seed: int) -> None:
        self._fit, self._held, self._split, self._noise = fit, held, split, noise
        self.times = times  # redraws that found a division
        self.seed = seed

    @property
    def places(self) -> pd.DataFrame:
        """One row per place, with the index of the data, so that `data.join(settled.places)` puts them together.

        `region` is the region in the fit, and `stays` the percent of redraws in which the place is in it. `runner_up` is
        the region it is in most often otherwise, and `runner_up_share` the percent of redraws in which it is there.
        """
        p, labels = self._fit._problem, self._fit._answer.labels
        own = np.arange(len(labels)), labels
        other = self._held.copy()
        other[own] = 0
        second, most = other.argmax(axis=1), other.max(axis=1)

        def spread(values: NDArray[Any], missing: Any) -> NDArray[Any]:
            out = np.full(p.total, missing)
            out[p.used] = values
            return out

        region = self._fit.labels
        runner_up = pd.Categorical.from_codes(spread(np.where(most > 0, second, -1), -1), region.cat.categories)
        return pd.DataFrame(
            {
                "region": region,
                "stays": spread(100 * self._held[own] / self.times, np.nan),
                "runner_up": pd.Series(runner_up, index=region.index),
                "runner_up_share": spread(100 * most / self.times, np.nan),
            }
        )

    @property
    def borders(self) -> pd.DataFrame:
        """One row for each pair of neighbours with a border between them in the fit or in any redraw.

        `from` and `to` are the places, by the index of the data. `redraws` is the percent of redraws with a border there,
        and `drawn` says if the fit has it. If the data has a geometry this is a GeoDataFrame with the line the two places
        share, which is empty if there is none.
        """
        p, geometry = self._fit._problem, self._fit._geometry
        drawn = self._drawn()
        shown = np.flatnonzero(drawn | (self._split > 0))
        pairs = p.pairs[shown]
        table = pd.DataFrame(
            {
                "from": p.names[pairs[:, 0]],
                "to": p.names[pairs[:, 1]],
                "redraws": 100 * self._split[shown] / self.times,
                "drawn": drawn[shown],
            }
        )
        if geometry is None:
            return table
        lines = _shared_lines(pairs, geometry.flat[p.used], p.own_nb)
        return gpd.GeoDataFrame(table, geometry=lines, crs=geometry.crs)

    @property
    def summary(self) -> pd.DataFrame:
        """One row: `times`, the redraws; `stays`, the average over the places; `under_half`, how many places are in
        their region in less than half of the redraws; and `borders_return`, the average over the borders of the fit.
        """
        stays = self._stays()
        drawn = self._drawn()
        back = 100 * self._split[drawn].mean() / self.times if drawn.any() else np.nan
        return pd.DataFrame(
            {"times": [self.times], "stays": [stays.mean()], "under_half": [int((stays < 50).sum())], "borders_return": [back]}
        )

    def plot(self, kind: Literal["places", "borders"] = "places", ax: Axes | None = None) -> Axes:
        """Draw a map. Needs matplotlib.

        `"places"` colours each place by how often it stays in its region, with the borders of the fit. `"borders"` draws
        borders darker and wider the more often they come back, also those that are not in the fit.
        """
        choice(kind, "kind", ("places", "borders"))
        if self._fit._geometry is None:
            raise GeoseamError("There is nothing to draw: the data has no geometry.")
        from matplotlib.lines import Line2D
        from matplotlib.patches import Patch

        geometry = self._fit._geometry
        shapes = gpd.GeoSeries(geometry.shapes, crs=geometry.crs)
        lines = self.borders
        lines = lines[~lines.is_empty].sort_values("redraws", kind="stable")
        if kind == "places":
            steps = ["under 50%", "50 to 74%", "75 to 89%", "90 to 98%", "99% or more"]
            fills = np.array(["#F3D9B8", "#E3A763", "#9DC3BC", "#4F9793", "#1D5F5E", "#D9D9D9"])
            stays = self.places["stays"].to_numpy()
            band = np.where(np.isnan(stays), 5, np.searchsorted([50, 75, 90, 99], stays, side="right"))
            ax = shapes.plot(ax=ax, color=fills[band], edgecolor="white", linewidth=0.3)
            if lines["drawn"].any():
                lines[lines["drawn"]].plot(ax=ax, color="#1A1A1A", linewidth=1.4)
            handles: list[Any] = [Patch(facecolor=c, label=s) for c, s in zip(fills, steps, strict=False)]
            ax.set_title("Redraws in which a place keeps its region")
        else:

            def ink(v: Any) -> Any:
                return 0.8 - 0.7 * v / 100

            def wide(v: Any) -> Any:
                return 0.5 + 3 * v / 100

            ax = shapes.plot(ax=ax, color="#ECE8DE", edgecolor="white", linewidth=0.3)
            if len(lines):
                redraws = lines["redraws"].to_numpy()
                lines.plot(ax=ax, color=[(v, v, v) for v in ink(redraws)], linewidth=wide(redraws))
            handles = [Line2D([], [], color=(ink(v),) * 3, linewidth=wide(v), label=f"{v}%") for v in (25, 50, 75, 100)]
            ax.set_title("Redraws with a border here")
        ax.legend(handles=handles, loc="lower left", frameon=False, fontsize="small")
        ax.set_axis_off()
        return ax

    def __repr__(self) -> str:
        s = self.summary.iloc[0]
        noise = "the standard errors given" if self._noise is None else f"{self._noise:g} of the spread of each variable"
        back = "not defined" if np.isnan(s["borders_return"]) else f"{s['borders_return']:.1f}% of redraws on average"
        return "\n".join(
            [
                f"<geoseam stability> {self._fit._answer.k} regions drawn again {count(self.times, 'time')}",
                f"Noise: {noise}",
                f"Places stay in their region: {s['stays']:.1f}% of redraws on average",
                f"In it less than half of the time: {int(s['under_half'])} of {count(len(self._held), 'place')}",
                f"Borders come back: {back}",
                f"Seed: {self.seed}",
            ]
        )

    def _stays(self) -> NDArray[np.float64]:
        labels = self._fit._answer.labels
        return 100 * self._held[np.arange(len(labels)), labels] / self.times

    def _drawn(self) -> NDArray[np.bool_]:
        labels, pairs = self._fit._answer.labels, self._fit._problem.pairs
        return labels[pairs[:, 0]] != labels[pairs[:, 1]]


def stability(fit: Fit, took: float, noise: Any, times: Any, effort: Any, seed: Any, cores: Any, progress: Any) -> Stability:
    """`took` is how many seconds the search of the fit took."""
    p, here = fit._problem, fit._answer
    error = _standard_errors(noise, p, fit._index)
    times = whole(times, "times", least=1)
    progress = flag(progress, "progress")
    expected: float | None = took
    if effort is not None:
        effort = number(effort, "effort", above=0)
        expected = took * effort / p.effort if p.seconds is None else None
        p = replace(p, effort=effort, seconds=None)
    if cores is not None:
        p = replace(p, cores=min(whole(cores, "cores", least=1), 1024))
    seed = new_seed(seed)
    p = replace(p, k=(here.k, here.k))

    _tell_length(times, expected)
    held = np.zeros((len(p.used), here.k), np.int64)  # in how many redraws each place is in each region
    split = np.zeros(len(p.pairs), np.int64)
    done = 0
    for i in _with_progress(times, progress):
        this = (seed + i + 1) % 2**53
        x = p.x + error * _core.noise(p.x.size, this).reshape(p.x.shape)
        try:
            answer: Answer = solve(replace(p, x=x, seed=this), quiet=True)
        except NoDivision:
            continue
        now = match_regions(here.labels, answer.labels)[answer.labels]
        known = np.flatnonzero(now >= 0)
        held[known, now[known]] += 1
        split += answer.labels[p.pairs[:, 0]] != answer.labels[p.pairs[:, 1]]
        done += 1
    if not done:
        raise NoDivision("No division was found in any of the redraws. Raise effort, or loosen the limits on size in the fit.")
    if done < times:
        gone = times - done
        tell(f"{gone} of the {times} redraws found no division within the limits, and {'is' if gone == 1 else 'are'} left out.")
    return Stability(fit, held, split, done, float(noise) if np.ndim(noise) == 0 else None, seed)


def _standard_errors(noise: Any, p: Problem, index: pd.Index) -> NDArray[np.float64]:
    """The spread of the noise for each value of the places used."""
    if np.ndim(noise) == 0:
        share = number(noise, "noise", least=0)
        return np.tile([share * np.sqrt(_mean((v - _mean(v)) ** 2)) for v in p.x.T], (len(p.x), 1))
    if isinstance(noise, pd.DataFrame):
        gone = [v for v in p.variables if v not in noise.columns]
        if gone:
            raise GeoseamError(
                f"noise has no column for {listed(gone)}. It needs the standard error of each variable, under the name of the "
                "variable."
            )
        columns = [one_per_place(noise[v], index, f"The column {v!r} of noise") for v in p.variables]
        if not all(is_number(c) for c in columns):
            raise GeoseamError("The standard errors in noise must be numeric.")
        error = np.column_stack([floats(c) for c in columns])
    else:
        try:
            error = np.asarray(noise, dtype=np.float64)
        except (TypeError, ValueError) as e:
            raise GeoseamError("noise must be one number, or a DataFrame with the standard error of every value.") from e
        if error.shape != (p.total, p.x.shape[1]):
            raise GeoseamError(
                f"noise must be one number, or have a row for each of the {count(p.total, 'place')} and a column for each of "
                f"the {count(p.x.shape[1], 'variable')}, not {' by '.join(str(v) for v in error.shape)}."
            )
    error = error[p.used]
    bad = ~(np.isfinite(error) & (error >= 0)).all(axis=1)
    if bad.any():
        raise GeoseamError(
            f"The standard errors in noise must be 0 or more, and none may be missing. Look at {places(p.names[bad])}."
        )
    return error


def _tell_length(times: int, took: float | None) -> None:
    """How long it will take, if that is more than half a minute. `took` is what one search took, in seconds."""
    if took is None or times * took < 30:
        return
    tell(
        f"Drawing the regions again {times} times takes about {duration(times * took)}. A smaller times or effort, or more "
        "cores, makes it shorter."
    )


def duration(seconds: float) -> str:
    if seconds < 55:
        return f"{10 * int(np.ceil(seconds / 10))} seconds"
    if seconds < 90:
        return "a minute"
    if seconds < 5400:
        return f"{seconds / 60:.0f} minutes"
    return f"{seconds / 3600:.1f} hours"


def _with_progress(times: int, show: bool) -> Iterator[int]:
    """Count the redraws, and after two seconds keep a line on the screen with how many are done and the time left.

    On the error stream, so that it does not get into what a script prints. Where a line cannot be written over, as in a
    log file, there is a new one for every tenth of the work instead.
    """
    out = sys.stderr
    over = show and out is not None and (out.isatty() or type(out).__module__.startswith("ipykernel"))
    start, last, shown = time.monotonic(), 0.0, 0
    try:
        for i in range(times):
            yield i
            spent = time.monotonic() - start
            if not show or out is None or spent < 2 or i + 1 == times:
                continue
            if (spent - last < 0.2) if over else (10 * (i + 1) // times == 10 * shown // times):
                continue
            left = duration(spent / (i + 1) * (times - i - 1))
            said = f"Drawing the regions again: {i + 1} of {times} done, about {left} left"
            out.write(f"\r{said:<78}" if over else said + "\n")
            out.flush()
            last, shown = spent, i + 1
    finally:
        if over and shown:
            out.write("\r" + " " * 78 + "\r")
            out.flush()


def match_regions(a: NDArray[np.integer], b: NDArray[np.integer]) -> NDArray[np.int64]:
    """For each region of `b` the region of `a` it stands for, the largest overlaps matched first.

    -1 if none is left that it shares a place with.
    """
    shared = np.zeros((a.max() + 1, b.max() + 1), np.int64)
    np.add.at(shared, (a, b), 1)
    out = np.full(shared.shape[1], -1, np.int64)
    while shared.max() > 0:
        j, i = np.unravel_index(shared.T.argmax(), shared.T.shape)  # ties as in R, which goes down the columns
        out[j] = i
        shared[i, :] = shared[:, j] = 0
    return out


def moved(a: NDArray[np.integer], b: NDArray[np.integer]) -> float:
    """Percent of places outside the region matched to theirs."""
    return float(100 * np.mean(match_regions(a, b)[b] != a))


def _shared_lines(pairs: Pairs, shapes: Shapes, loose: bool) -> Shapes:
    """The line each pair of places shares, empty if there is none.

    Outlines may not meet exactly: places can overlap a little, and with neighbours that were given (`loose`) there can be
    gaps between simplified ones. Then what counts is the outline of the first place within 2% of the width of the smaller
    place from the second.
    """
    out = np.full(len(pairs), shapely.LineString(), object)
    solid = np.flatnonzero((shapely.get_dimensions(shapes[pairs]) == 2).all(axis=1))
    a, b = shapes[pairs[solid]].T
    with valid_shapes("The shared borders could not be drawn."):
        if not loose:
            out[solid] = _lines(shapely.intersection(shapely.boundary(a), shapely.boundary(b)))
            rest = shapely.relate_pattern(a, b, "T********")
            a, b, solid = a[rest], b[rest], solid[rest]
        near = 0.02 * np.sqrt(np.minimum(shapely.area(a), shapely.area(b)))
        out[solid] = _lines(shapely.intersection(shapely.boundary(a), shapely.buffer(b, near, quad_segs=30)))
    return out


def _lines(shapes: Shapes) -> Shapes:
    """The lines in each shape as one, without its points."""
    out = np.full(len(shapes), shapely.LineString(), object)
    parts, of = shapely.get_parts(shapes, return_index=True)
    parts, again = shapely.get_parts(parts, return_index=True)  # lines inside a collection
    long = shapely.get_dimensions(parts) == 1
    if long.any():
        lines = shapely.multilinestrings(parts[long], indices=of[again][long], out=np.full(len(shapes), None, object))
        some = ~shapely.is_missing(lines)
        out[some] = shapely.line_merge(lines[some])
    return out
