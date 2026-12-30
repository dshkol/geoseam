"""Which places are neighbours, how much border they share, and links to islands.

Pairs are an array with two columns of positions, the smaller first, each pair once and in order.

All topology is worked out on the coordinates as they stand. Shared borders have the same coordinates on both sides, so
nothing is lost for longitude and latitude. The cost: borders that meet only across the antimeridian are not seen.
"""

from __future__ import annotations

from collections.abc import Callable, Iterator
from contextlib import contextmanager
from functools import partial
from itertools import chain
from typing import Any

import numpy as np
import pandas as pd
import pyproj
import shapely
from numpy.typing import NDArray

from . import _core
from ._checks import GeoseamError, count, listed, places

Pairs = NDArray[np.int64]
Shapes = NDArray[np.object_]

_FORMS = (
    "nb takes a libpysal Graph or W, a dict, a list with the neighbours of each place, a two-column array of pairs of "
    "positions, a square array or a SciPy sparse matrix."
)


@contextmanager
def valid_shapes(what: str) -> Iterator[None]:
    """Turn a complaint of GEOS about a shape into one that says what to do."""
    try:
        yield
    except shapely.errors.GEOSException as e:
        raise GeoseamError(f"{what} The reason: {str(e).rstrip('.')}. Try .make_valid() on the geometry.") from e


def empty(shapes: Shapes) -> NDArray[np.bool_]:
    return shapely.is_missing(shapes) | shapely.is_empty(shapes)


def all_polygons(shapes: Shapes) -> bool:
    return bool((empty(shapes) | (shapely.get_dimensions(shapes) == 2)).all())


def new_pairs(a: Any, b: Any, n: int) -> Pairs:
    a, b = np.asarray(a, dtype=np.int64), np.asarray(b, dtype=np.int64)
    low, high = np.minimum(a, b), np.maximum(a, b)
    key = np.unique((low * n + high)[low != high])
    return np.column_stack([key // n, key % n]) if n else np.empty((0, 2), np.int64)


def pieces(n: int, *pairs: Pairs) -> NDArray[np.int32]:
    """Which separate piece of the map each place is in, from 0 in order of first appearance."""
    a, b = np.vstack(pairs).astype(np.int32).T
    return _core.pieces(n, a.copy(), b.copy())


def locations(shapes: Shapes, crs: pyproj.CRS | None) -> NDArray[np.float64] | None:
    """The middle of each place, to measure how far regions sprawl. None if a place has no location.

    In map units, or for longitude and latitude as a point on a globe, rounded to a millimetre so that it is the same in R.
    """
    if empty(shapes).any():
        return None
    at = shapely.get_coordinates(shapely.centroid(shapes))
    if crs is None or not crs.is_geographic:
        return at
    lon, lat = (at * np.pi / 180).T
    globe = np.column_stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
    return np.floor(globe * 2**33 + 0.5) / 2**33


def pairs_from_polygons(shapes: Shapes, corners: bool) -> Pairs:
    """Places are neighbours when they share an edge, or with `corners` also when they only touch at a point."""
    if not all_polygons(shapes):
        raise GeoseamError(
            "Neighbours can only be worked out from polygons. Give them in nb, for instance from "
            "libpysal.graph.Graph.build_knn()."
        )
    with valid_shapes("The neighbours could not be worked out."):
        a, b = shapely.STRtree(shapes).query(shapes, predicate="intersects")
        pairs = new_pairs(a, b, len(shapes))
        if not corners:  # their edges meet along a line, or the places overlap
            a, b = shapes[pairs[:, 0]], shapes[pairs[:, 1]]
            pairs = pairs[shapely.relate_pattern(a, b, "****1****") | shapely.relate_pattern(a, b, "T********")]
    return pairs


def pairs_from_nb(nb: Any, index: pd.Index) -> Pairs:
    """Pairs from any of the forms in which neighbours are given, for places called `index`."""
    n = len(index)
    if isinstance(nb, (pd.DataFrame, pd.Series)):
        raise GeoseamError(
            f"nb must not be a {type(nb).__name__}: use .to_numpy() for a matrix or pairs, .to_dict() for lists. {_FORMS}"
        )
    if hasattr(nb, "adjacency") and hasattr(nb, "unique_ids"):  # libpysal Graph
        links = nb.adjacency
        a, b = (links.index.get_level_values(i) for i in (0, 1))
        a, b = _positions(pd.Index(nb.unique_ids), a, b, index)
        keep = _linked(links.to_numpy())
        return new_pairs(a[keep], b[keep], n)
    if hasattr(nb, "neighbors") and hasattr(nb, "id_order"):  # libpysal W
        weights = getattr(nb, "weights", None)
        if weights is None:
            return _from_dict(nb.neighbors, index)
        flat = np.array(list(chain.from_iterable(weights[i] for i in nb.neighbors)), dtype=float)
        return _from_dict(nb.neighbors, index, _linked(flat))
    if isinstance(nb, dict):
        return _from_dict(nb, index)
    if hasattr(nb, "tocsr"):  # any SciPy sparse matrix; by way of CSR, which adds up repeated entries
        _check_square(nb.shape, n)
        m = nb.tocsr().tocoo()
        keep = _linked(m.data)
        return new_pairs(m.row[keep], m.col[keep], n)
    if isinstance(nb, np.ma.MaskedArray):
        raise GeoseamError("nb must not be a masked array.")
    if isinstance(nb, np.ndarray) and nb.ndim == 2:
        if nb.shape != (n, n) and nb.shape[1] == 2:
            return _checked_pairs(nb[:, 0], nb[:, 1], n)
        return _from_square(nb, n)
    if isinstance(nb, (list, tuple, np.ndarray)):
        return _from_list(list(nb), n)
    raise GeoseamError(f"nb is a {type(nb).__name__}. {_FORMS}")


def _linked(weights: NDArray[Any]) -> NDArray[np.bool_]:
    """A stored zero is no link; any other weight is one."""
    if weights.dtype.kind not in "biuf":
        raise GeoseamError("The weights in nb must be numbers.")
    if np.isnan(weights).any():
        raise GeoseamError("nb has missing weights.")
    return weights != 0


def _check_square(shape: tuple[int, ...], n: int) -> None:
    if shape != (n, n):
        raise GeoseamError(f"nb is {' by '.join(str(v) for v in shape)}, and there are {count(n, 'place')}. {_FORMS}")


def _from_square(m: NDArray[Any], n: int) -> Pairs:
    _check_square(m.shape, n)
    a, b = np.nonzero(_linked(m))
    return new_pairs(a, b, n)


def _checked_pairs(a: Any, b: Any, n: int) -> Pairs:
    try:
        a, b = np.asarray(a), np.asarray(b)
    except ValueError:  # lists of unequal lengths
        a = b = np.empty(1, object)
    for v in (a, b):
        if v.size and v.dtype.kind not in "iu":
            raise GeoseamError(f"The neighbours in nb must be whole numbers, positions from 0 to {n - 1}.")
        if v.size and (v.min() < 0 or v.max() >= n):
            wrong = v[(v < 0) | (v >= n)]
            raise GeoseamError(f"The neighbours in nb must be positions from 0 to {n - 1}, not {listed(np.unique(wrong))}.")
    return new_pairs(a, b, n)


def _from_list(rows: list[Any], n: int) -> Pairs:
    if any(isinstance(r, (str, bytes, dict)) or not hasattr(r, "__iter__") for r in rows):
        raise GeoseamError(f"nb must be a list with the neighbours of each place, or a list of pairs. {_FORMS}")
    rows = [list(r) for r in rows]
    size = np.array([len(r) for r in rows], dtype=np.int64)
    if len(rows) == n and n > 1 and (size == n).all():  # nobody has n neighbours, so this is a matrix
        return _from_square(np.asarray(rows), n)
    if (size == 2).all() and (len(rows) != n or n > 2):
        if len(rows) == n:
            raise GeoseamError(
                f"nb has {n} entries of two numbers, which can be {n} pairs or the two neighbours of each place. Use a "
                "NumPy array for pairs, or a dict for neighbours."
            )
        return _checked_pairs([r[0] for r in rows], [r[1] for r in rows], n)
    if len(rows) != n:
        raise GeoseamError(f"nb has neighbours for {count(len(rows), 'place')}, and there are {n:,}.")
    return _checked_pairs(np.repeat(np.arange(n), size), list(chain.from_iterable(rows)), n)


def _from_dict(nb: Any, index: pd.Index, keep: NDArray[np.bool_] | None = None) -> Pairs:
    if any(isinstance(v, (str, bytes)) or not hasattr(v, "__iter__") for v in nb.values()):
        raise GeoseamError("Each entry of nb must be a list of neighbours.")
    a = [i for i, others in nb.items() for _ in others]
    b = list(chain.from_iterable(nb.values()))
    names = pd.Index(list(dict.fromkeys(chain(nb, b))), tupleize_cols=isinstance(index, pd.MultiIndex))
    at, to = _positions(names, a, b, index)
    return new_pairs(at, to, len(index)) if keep is None else new_pairs(at[keep], to[keep], len(index))


def _positions(names: pd.Index, a: Any, b: Any, index: pd.Index) -> tuple[NDArray[np.int64], NDArray[np.int64]]:
    """Where the places called `a` and `b` in nb stand in the data: by its index, or else as positions."""
    n = len(index)
    for known in ([index] if index.is_unique else []) + [pd.RangeIndex(n)]:
        if len(names) == n and (known.get_indexer(names) >= 0).all():
            many = isinstance(known, pd.MultiIndex)
            a, b = (known.get_indexer(pd.Index(v, tupleize_cols=many) if len(v) else known[:0]) for v in (a, b))
            return a, b
    if not index.is_unique:
        raise GeoseamError(
            "The index of data has repeats, so the names in nb cannot be matched to it. Give neighbours by position, from "
            f"0 to {n - 1}, or use data.reset_index()."
        )
    strange, absent = names[index.get_indexer(names) < 0], index[names.get_indexer(index) < 0]
    said = [f"not in data: {listed(strange)}"] if len(strange) else []
    said += [f"not in nb: {listed(absent)}"] if len(absent) else []
    raise GeoseamError(
        f"The names in nb are not those in the index of data ({'; '.join(said)}). They must be the same, in any order, or "
        f"positions from 0 to {n - 1}. A place without neighbours needs an empty entry."
    )


def check_islands(pairs: Pairs, names: pd.Index, touching: Callable[[], Pairs] | None = None) -> None:
    """Stop if the map is in pieces. `touching` gives the pairs with corners, if those were not counted."""
    piece = pieces(len(names), pairs)
    if piece.max() == 0:
        return
    apart = names[piece != np.bincount(piece).argmax()]
    fewer = touching is not None and pieces(len(names), touching()).max() < piece.max()
    raise GeoseamError(
        f"The map is in {piece.max() + 1} separate pieces. Apart from the largest piece: {places(apart)}. Use "
        "islands='link' to join each piece to its nearest one, or give the links in nb."
        + (" Some touch at a corner; corners=True counts that as being neighbours." if fewer else "")
    )


def inner_points(shapes: Shapes) -> NDArray[np.float64]:
    """A point well inside each place.

    All move together by a millionth of the map's size, askew. On a regular grid a line can run exactly through the inner
    points; this way each of them is on one side of it, and the same side.
    """
    if empty(shapes).any():
        raise GeoseamError("A layer cannot be laid between places with an empty geometry.")
    left, low, right, top = shapely.total_bounds(shapes)
    with valid_shapes("No point inside each place could be found."):
        points = shapely.get_coordinates(shapely.point_on_surface(shapes))
    return points + 1e-6 * max(right - left, top - low) * np.array([0.83, 0.55])


def ways_between(pairs: Pairs, points: NDArray[np.float64]) -> Shapes:
    return shapely.linestrings(points[pairs])


def crossed(ways: Shapes, wall: Shapes) -> NDArray[np.bool_]:
    out = np.zeros(len(ways), bool)
    if len(ways):  # Shapely prepares what is looked up in the tree, and a river has the most corners
        with valid_shapes("The barrier could not be laid over the map."):
            out[shapely.STRtree(ways).query(wall, predicate="intersects")[1]] = True
    return out


def join_islands(
    pairs: Pairs,
    blocked: NDArray[np.bool_],
    areas: list[NDArray[np.int64]],
    walls: list[Shapes],
    shapes: Shapes | None,
    everything: Shapes | None,
    names: pd.Index,
    longlat: bool,
) -> Pairs:
    """The links that join each piece to the nearest place on the same side of every seam that is never crossed.

    The same side is the same area in each of `areas`, and for `walls` a link that does not cross them. `blocked` are the
    pairs such a seam separates, so a piece can also be cut off inside its own area. One with nowhere to go stays apart.

    A link past the end of a wall has to stay on the map, `everything` with the places left out; otherwise it would go
    round the outside and join the two sides. Only pieces apart without the wall can leave it.
    """
    n = len(names)
    links = np.empty((0, 2), np.int64)
    open_pairs = pairs[~blocked]
    if pieces(n, open_pairs).max() == 0:
        return links
    if shapes is None or everything is None:
        raise GeoseamError("islands='link' needs the geometry of the places to find the nearest ones.")
    if empty(shapes).any():
        raise GeoseamError(f"Islands cannot be linked: the geometry of {places(names[empty(shapes)])} is empty.")
    area = np.unique(np.column_stack([np.zeros(n, np.int64), *areas]), axis=0, return_inverse=True)[1].reshape(n)
    near = pairs[area[pairs[:, 0]] == area[pairs[:, 1]]]  # as if there were no walls
    part = np.zeros(n, np.int64)
    if walls:
        points = inner_points(shapes)
        land = outline_of(everything)
        shapely.prepare(land)
        part = parts_of(land, walls, points)
    if longlat:  # a degree of longitude is shorter than one of latitude
        _, low, _, top = shapely.total_bounds(shapes)
        shrink = np.array([np.cos(np.pi * (low + top) / 360), 1])
        shapes = shapely.transform(shapes, lambda xy: xy * shrink)
    # Pieces only grow, so the same key is the same two sets of places. What was the shortest link between them, or that
    # there was none, still holds in the next round, unless the link has stopped being one between islands.
    known: dict[tuple[int, int, int], tuple[int, int, float] | None] = {}
    while True:
        piece, whole = pieces(n, open_pairs, links), pieces(n, near, links)
        found = []
        for here in (np.flatnonzero(area == a) for a in range(area.max() + 1)):
            size = np.bincount(piece[here])
            for p in np.flatnonzero(size):
                if p == size.argmax():
                    continue
                inside, outside = here[piece[here] == p], here[piece[here] != p]
                free = None
                if walls:
                    outside = outside[np.isin(part[outside], part[inside]) | (whole[outside] != whole[inside[0]])]
                    free = partial(_is_free, land, walls, points, whole)
                key = (inside[0], len(inside), len(outside))
                if len(outside) == 0:
                    continue
                link = known.get(key)
                if key not in known or (link and free and not free(np.array([link[:2]]))[0]):
                    link = known[key] = _nearest_link(inside, outside, shapes, part, whole, free)
                if link:
                    found.append(link)
        if not found:
            return links
        if walls:  # one at a time: each link decides what counts as an island for the next
            found = [min(found, key=lambda link: link[2])]
        a, b, _ = zip(*found, strict=True)
        links = new_pairs([*links[:, 0], *a], [*links[:, 1], *b], n)


def _is_free(
    land: shapely.Geometry, walls: list[Shapes], points: NDArray[np.float64], whole: NDArray[np.int32], ends: Pairs
) -> NDArray[np.bool_]:
    """Which links cross no wall, and stay on the land or lead to another island."""
    ways = ways_between(ends, points)
    ok = shapely.covers(land, ways) | (whole[ends[:, 0]] != whole[ends[:, 1]])
    for wall in walls:
        ok &= ~crossed(ways, wall)
    return ok


def _nearest_link(
    inside: NDArray[np.int64],
    outside: NDArray[np.int64],
    shapes: Shapes,
    part: NDArray[np.int64],
    whole: NDArray[np.int32],
    free: Callable[[Pairs], NDArray[np.bool_]] | None,
) -> tuple[int, int, float] | None:
    """The shortest link from one set of places to another, and its length; None if none of them is free."""
    near = outside[shapely.STRtree(shapes[outside]).nearest(shapes[inside])]
    far = shapely.distance(shapes[inside], shapes[near])
    best = far.argmin()
    # Several places can be equally near, for instance at a corner. Take the first, whatever order the tree has.
    to = outside[shapely.distance(shapes[inside[best]], shapes[outside]).argmin()]
    if free is None or free(np.array([[inside[best], to]]))[0]:
        return inside[best], to, far[best]
    # Only places in the same part of the land, or on different islands, can be joined without crossing a wall.
    hope = (part[outside][:, None] == part[inside]) | (whole[outside][:, None] != whole[inside])
    b, a = np.nonzero(hope)
    ends = np.column_stack([inside[a], outside[b]])
    far = shapely.distance(shapes[ends[:, 0]], shapes[ends[:, 1]])
    order = np.argsort(far, kind="stable")
    for some in np.split(order, range(1000, len(order), 1000)):
        ok = np.flatnonzero(free(ends[some]))
        if len(ok):
            return *ends[some[ok[0]]], far[some[ok[0]]]
    return None


def outline_of(shapes: Shapes) -> shapely.Geometry:
    """The land the places cover, without its holes."""
    shapes = shapes[~empty(shapes)]
    if not all_polygons(shapes):
        return shapely.buffer(shapely.convex_hull(shapely.union_all(shapes)), 1e-6)
    try:
        land = shapely.union_all(shapes)
    except shapely.errors.GEOSException:
        land = shapely.union_all(shapely.make_valid(shapes))
    parts = shapely.get_parts(land)
    parts = parts[shapely.get_dimensions(parts) == 2]
    return shapely.union_all(shapely.polygons(shapely.get_exterior_ring(parts)))


def parts_of(land: shapely.Geometry, walls: list[Shapes], points: NDArray[np.float64]) -> NDArray[np.int64]:
    """Which part of the land each point is in, once the walls cut it up.

    No link on the land leads from one part to another, which saves trying them all.
    """
    lines = np.concatenate(walls)
    lines = lines[shapely.intersects(land, lines)]
    solid = shapely.get_dimensions(lines) == 2
    lines = np.concatenate([[shapely.boundary(land)], shapely.boundary(lines[solid]), lines[~solid]])
    parts = shapely.get_parts(shapely.polygonize([shapely.union_all(lines)]))
    out = np.full(len(points), -1, np.int64)
    at, part = shapely.STRtree(parts).query(shapely.points(points), predicate="within")
    out[at] = part
    return out


def border_lengths(pairs: Pairs, shapes: Shapes | None, crs: pyproj.CRS | None) -> NDArray[np.float64]:
    """The length each pair of neighbours shares, in metres for longitude and latitude, else in map units."""
    if shapes is None or not all_polygons(shapes):
        raise GeoseamError("border='length' needs polygons.")
    with valid_shapes("The shared borders could not be measured."):
        outline = shapely.boundary(shapes)
        shared = shapely.intersection(outline[pairs[:, 0]], outline[pairs[:, 1]])
    length = _metres(shared, crs) if crs is not None and crs.is_geographic else shapely.length(shared)
    length = np.nan_to_num(length)
    if length.sum() == 0:
        raise GeoseamError("border='length' found no shared borders: neighbours meet only at points, or not at all.")
    return length


def _metres(lines: Shapes, crs: pyproj.CRS) -> NDArray[np.float64]:
    parts, line = shapely.get_parts(lines, return_index=True)
    parts, again = shapely.get_parts(parts, return_index=True)  # a line string inside a collection
    line = line[again]
    xy, part = shapely.get_coordinates(parts, return_index=True)
    step = np.flatnonzero(part[1:] == part[:-1])
    globe = crs.get_geod() or pyproj.Geod(ellps="WGS84")
    _, _, metres = globe.inv(*xy[step].T, *xy[step + 1].T)
    return np.bincount(line[part[step]], metres, len(lines))
