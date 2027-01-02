"""Lines on the map that borders are drawn towards."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

import geopandas as gpd
import numpy as np
import pandas as pd
import pyproj
import shapely
from numpy.typing import NDArray

from ._arrays import is_geometry, named_column, one_per_place
from ._checks import GeoseamError, choice, count, flag, number, plain, tell
from ._neighbours import Pairs, Shapes, crossed, empty, inner_points, valid_shapes, ways_between


@dataclass(frozen=True, eq=False)
class Seam:
    """Where borders should run, made by :func:`seam`."""

    x: Any
    strength: float
    never_cross: bool
    kind: str
    name: str | None

    def __repr__(self) -> str:
        name = self.name or (self.x if isinstance(self.x, str) else type(self.x).__name__)
        return f"<geoseam seam> {name}, {'never crossed' if self.never_cross else f'strength {plain(self.strength)}'}"


def seam(
    x: Any,
    strength: float = 1,
    never_cross: bool = False,
    kind: Literal["auto", "areas", "barrier"] = "auto",
    name: str | None = None,
) -> Seam:
    """Say where borders should run: along counties, earlier regions, or a map layer.

    Give one, or a list of several, to the `seams` argument of :func:`geoseam`.

    Parameters
    ----------
    x : str, array, Series, GeoDataFrame or GeoSeries
        A column of the data, a value for each place, or a layer of polygons or lines with a CRS, such as
        geopandas.read_file() gives. A Series is matched by its index, an array goes by position.
    strength : float
        How strongly borders follow the seam: 0 or more. Where several seams meet, the strongest one counts. See Notes.
    never_cross : bool
        If True, no region may lie on both sides of the seam.
    kind : {"auto", "areas", "barrier"}
        How to read a layer. "auto" takes polygons as areas and lines as barriers. "barrier" lets polygons, such as a wide
        river or lakes, separate the places on either side of them.
    name : str, optional
        What to call the seam in tables and messages. By default the name of the column or Series, or "layer 1",
        "layer 2" and so on.

    Notes
    -----
    **Strength.** At 0 the seam makes no difference. At 1, the default, the search does not hold borders along it
    against a division, and keeps only the other borders simple. (The border complexity in `fit.summary` still counts
    them all.) Above 1 they count in a division's favour: around 2 the seam is clearly preferred, and from about 4 it
    can outweigh the data. Look then for thin strips along the seam whose places have little in common. These steps are
    a rule of thumb from one map. If no region may cross the seam, use `never_cross` and not a high strength. How much
    border complexity counts at all is set by `simplicity` in :func:`geoseam`. A preferred seam needs it to be above 0,
    and is an error otherwise. `never_cross` works without.

    **Areas.** A column or a layer of polygons puts every place in one area, and the border between two neighbours is on
    the seam when their areas differ. A place goes to the polygon that covers the largest part of it, however small, and
    places outside every polygon count as an area of their own.

    **Barriers.** For rivers and roads, think first about whether they must divide the regions, and use `never_cross` if
    so. As a preference they only move borders towards the line, and the regions usually explain a little less. A layer of lines
    separates two neighbours when the straight line between a point well inside one and a point well inside the other
    crosses the layer at least once. The layer does not have to follow the borders of the places exactly. Many maps
    draw a wide river as a long, thin polygon that covers the water. Like any polygon it is then read as an area, and the
    places along both of its banks can be put in it together. Give it with `kind="barrier"` to separate the two banks
    instead. A line that ends halfway separates only the places it passes between. In a dense street
    network nearly every pair of places is separated, which says nothing; keep the main roads.

    **Seams that are never crossed** can leave places cut off from the rest of their side. Each such piece needs a region
    of its own, unless `islands="link"` in :func:`geoseam` joins it to the nearest place on the same side. For a barrier
    that is the nearest place a straight link reaches without crossing it or leaving the map; only real islands are linked
    over open water.

    Layers are moved to the CRS of the data. For longitude and latitude, lines are taken as straight between coordinates.
    Layers that cross the antimeridian are not handled.

    Examples
    --------
    >>> from geoseam import seam
    >>> seam("county", strength=2)
    <geoseam seam> county, strength 2
    """
    if x is None:
        raise GeoseamError("x must say where the seam is.")
    if name is not None and not isinstance(name, str):
        raise GeoseamError(f"name must be text, not {name!r}.")
    return Seam(
        x=x,
        strength=number(strength, "strength", least=0),
        never_cross=flag(never_cross, "never_cross"),
        kind=choice(kind, "kind", ("auto", "areas", "barrier")),
        name=name,
    )


@dataclass(frozen=True)
class Guide:
    """A seam laid over the data: an area for each place, -1 where it is missing, or a wall between them."""

    name: str
    strength: float
    never_cross: bool
    from_layer: bool
    area: NDArray[np.int64] | None = None
    wall: Shapes | None = None


def read_seams(
    seams: Any, data: pd.DataFrame | None, index: pd.Index, shapes: Shapes | None, crs: pyproj.CRS | None
) -> list[Guide]:
    seams = [] if seams is None else [seams] if isinstance(seams, Seam) else seams
    seams = list(seams) if isinstance(seams, Iterable) else [None]
    if not all(isinstance(s, Seam) for s in seams):
        raise GeoseamError("seams must be a seam(), or a list of them.")
    values = [_look_up(s.x, data) for s in seams]
    guides = []
    for s, x, name in zip(seams, values, _names(seams, values), strict=True):
        what = f"Seam '{name}'"
        if isinstance(x, gpd.GeoSeries):
            area, wall = _read_layer(x, s.kind, what, shapes, crs)
        else:
            if s.kind == "barrier":
                raise GeoseamError(f"{what} is not a layer, so it cannot be a barrier.")
            if isinstance(x, shapely.Geometry) or (
                pd.api.types.is_list_like(x) and isinstance(next(iter(x), None), shapely.Geometry)
            ):
                raise GeoseamError(f"{what} has shapes without a CRS. Put them in a geopandas.GeoSeries(..., crs=...).")
            if isinstance(x, (pd.DataFrame, dict)):
                raise GeoseamError(
                    f"{what} must be a column, a value for each place, or a layer, not {type(x).__name__}. A layer is a "
                    "GeoDataFrame or a GeoSeries; geopandas.GeoDataFrame(..., geometry=..., crs=...) makes one."
                )
            x = one_per_place(x, index, what)
            try:
                area, wall = pd.factorize(x)[0].astype(np.int64), None
            except TypeError as e:
                raise GeoseamError(f"{what} must have one plain value for each place, such as a name or a number.") from e
        guides.append(Guide(name, s.strength, s.never_cross, isinstance(x, gpd.GeoSeries), area, wall))
    return guides


FILES = {".gpkg", ".shp", ".geojson", ".json", ".kml", ".fgb", ".gdb", ".parquet"}


def _look_up(x: Any, data: pd.DataFrame | None) -> Any:
    """A column by its name, and any layer as a GeoSeries."""
    if isinstance(x, (str, Path)) and (data is None or x not in data.columns) and Path(x).suffix.lower() in FILES:
        raise GeoseamError(f"A seam is the file '{x}'. Read it first: seam(geopandas.read_file('{x}')).")
    x = named_column(data, x, "a seam")
    if isinstance(x, gpd.GeoDataFrame):
        if x.active_geometry_name is None:
            raise GeoseamError("A seam is a GeoDataFrame without a geometry column.")
        return x.geometry.rename(None)
    return gpd.GeoSeries(x) if is_geometry(x) else x


def _names(seams: list[Seam], values: list[Any]) -> list[str]:
    """One name for each seam, all different."""
    names: list[str] = []
    unnamed = {"layer": 0, "values": 0}
    for s, x in zip(seams, values, strict=True):
        name = s.name or (s.x if pd.api.types.is_scalar(s.x) else getattr(x, "name", None))
        layer = isinstance(x, gpd.GeoSeries)
        if name is None or (layer and name == "geometry" and not isinstance(s.x, str)):  # what GeoPandas calls any layer
            word = "layer" if layer else "values"
            unnamed[word] += 1
            name = f"{word} {unnamed[word]}"
        name, twin = str(name), 1
        base = name
        while name in names:
            name, twin = f"{base} {twin}", twin + 1
        names.append(name)
    return names


def _read_layer(
    layer: gpd.GeoSeries, kind: str, what: str, shapes: Shapes | None, crs: pyproj.CRS | None
) -> tuple[NDArray[np.int64] | None, Shapes | None]:
    if shapes is None:
        raise GeoseamError(f"{what} is a layer, and there is no geometry to lay it over.")
    layer = layer[~empty(layer.to_numpy())]
    if len(layer) == 0:
        raise GeoseamError(f"{what} is an empty layer.")
    dims = shapely.get_dimensions(layer.to_numpy())
    if (dims == 0).any():
        raise GeoseamError(f"{what} has points in it; a seam needs lines or polygons.")
    if kind == "auto" and len(np.unique(dims)) > 1:
        raise GeoseamError(
            f"{what} mixes lines and polygons. Use kind='barrier' if both separate the places on either side of them, or "
            "split the layer."
        )
    if kind == "areas" and (dims != 2).any():
        raise GeoseamError(f"{what} has lines in it, and only polygons are areas.")
    if (layer.crs is None) != (crs is None):
        raise GeoseamError(
            f"{what} and the data must both have a CRS, or neither. {'The seam' if layer.crs is None else 'The data'} has "
            "none; say which CRS its coordinates are in with .set_crs()."
        )
    if crs is not None and layer.crs != crs:
        layer = _moved(layer, crs, what)
    flat = shapely.force_2d(layer.to_numpy())
    if kind == "barrier" or (dims == 1).all():
        return None, flat
    return _covering_area(shapes, flat, what), None


def _moved(layer: gpd.GeoSeries, crs: pyproj.CRS, what: str) -> gpd.GeoSeries:
    """The layer in another CRS, without the parts far away for which that has no coordinates."""
    layer = layer.to_crs(crs)
    xy, at = shapely.get_coordinates(layer.to_numpy(), return_index=True)
    broken = np.unique(at[~np.isfinite(xy).all(axis=1)])
    if len(broken) == 0:
        return layer
    out, lost = layer.to_numpy().copy(), 0
    for i in broken:
        parts = shapely.get_parts(out[i])
        fine = np.array([np.isfinite(shapely.get_coordinates(p)).all() for p in parts])
        lost += int((~fine).sum())
        out[i] = type(out[i])(list(parts[fine])) if len(parts) > 1 and fine.any() else None
    left_out = "was left out" if lost == 1 else "were left out"
    tell(f"{what}: {count(lost, 'shape')} could not be moved to the CRS of the data and {left_out}.")
    out = out[~shapely.is_missing(out)]
    if len(out) == 0:
        raise GeoseamError(f"{what} could not be moved to the CRS of the data; it lies too far away.")
    return gpd.GeoSeries(out, crs=crs)


def _covering_area(places: Shapes, layer: Shapes, what: str) -> NDArray[np.int64]:
    """For each place, 1 and up for the polygon of the layer that covers most of it, or 0 where there is none."""
    area = np.zeros(len(places), np.int64)
    known = ~empty(places)
    solid = bool((shapely.get_dimensions(places[known]) == 2).all())
    straddling = mostly_outside = 0
    with valid_shapes(f"{what} could not be laid over the places."):
        if not solid:
            places = places.copy()
            places[known] = shapely.point_on_surface(places[known])
        tree = shapely.STRtree(layer)
        place, inside = tree.query(places, predicate="covered_by")
        order = np.lexsort([inside, place])[::-1]  # so that the first polygon is written last
        area[place[order]] = inside[order] + 1
        if solid:
            rest = np.flatnonzero(known & (np.bincount(place, minlength=len(places)) != 1))
            place, part = tree.query(places[rest], predicate="intersects")
            place = rest[place]
            covered = shapely.area(shapely.intersection(places[place], layer[part]))
            place, part, covered = (v[covered > 0] for v in (place, part, covered))
            order = np.lexsort([part, -covered, place])
            largest = order[np.unique(place[order], return_index=True)[1]]
            area[place[largest]] = part[largest] + 1
            share = covered[largest] / shapely.area(places[place[largest]])
            straddling, mostly_outside = int((share < 0.9).sum()), int((share < 0.5).sum())
    given = int((area > 0).sum())
    if mostly_outside > given / 2:
        tell(
            f"{what}: {mostly_outside:,} of the {given:,} places given to its polygons lie mostly outside them. For a river "
            "or lakes that should separate the places on either side, use kind='barrier'."
        )
    elif straddling > 0.1 * len(places):
        tell(
            f"{what}: {straddling:,} of {len(places):,} places have more than a tenth of their area outside the polygon "
            "they were given to."
        )
    outside = int(((area == 0) & known).sum())
    if 0 < outside < len(places):
        lie = "lies" if outside == 1 else "lie"
        tell(f"{what}: {count(outside, 'place')} {lie} in none of its polygons, and count as an area of their own.")
    return area


def mark_pairs(guides: list[Guide], pairs: Pairs, shapes: Shapes | None) -> NDArray[np.bool_]:
    """Which pairs of neighbours each seam separates: a row for each pair, a column for each seam."""
    marks = np.zeros((len(pairs), len(guides)), bool)
    ways = None
    for j, g in enumerate(guides):
        if g.area is not None:
            marks[:, j] = g.area[pairs[:, 0]] != g.area[pairs[:, 1]]
        elif g.wall is not None and shapes is not None:
            if ways is None:
                ways = ways_between(pairs, inner_points(shapes))
            marks[:, j] = crossed(ways, g.wall)
    return marks


def warn_seams(guides: list[Guide], marks: NDArray[np.bool_], busy: NDArray[np.bool_]) -> None:
    """A layer that separates nothing, or nearly everything, is probably not the one that was meant. Nor is a column with
    a value of its own for each place, such as an identifier."""
    for j, g in enumerate(guides):
        hit = int(marks[:, j].sum())
        if not g.from_layer and g.area is not None and 1 < len(marks) == hit and len(np.unique(g.area)) == len(g.area):
            tell(
                f"Seam '{g.name}' has a different value for every place, so it guides nothing. It should name larger areas, "
                "such as the county of each place."
            )
        if not g.from_layer or len(marks) == 0:
            continue
        if hit == 0 and not busy[j]:
            tell(f"Seam '{g.name}' separates no neighbouring places, so it changes nothing.")
        elif hit > len(marks) / 2:
            tell(
                f"Seam '{g.name}' separates {hit:,} of the {len(marks):,} pairs of neighbours. A seam that is nearly "
                "everywhere guides nothing; keep only the main lines."
            )
