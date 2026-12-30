"""Maps to test on, and what must hold for any answer, worked out from the definitions."""

import geopandas as gpd
import numpy as np
import shapely

import geoseam


def squares(rows, cols, crs=None):
    """Squares of side 1, `cols` in a row, numbered along the rows, with a west-east and a south-north value."""
    row, col = (v.ravel() for v in np.indices((rows, cols)))
    return gpd.GeoDataFrame(
        {"col": col + 1, "row": row + 1, "a": np.sin(col + 1) + (row + 1) / 3, "b": np.cos((row + 1) * (col + 1))},
        geometry=shapely.box(col, row, col + 1, row + 1),
        crs=crs,
    )


def irregular(n=100, crs=32618, seed=3):
    """Places of irregular shape, with two noisy values that change across the map and one count of people."""
    r = np.random.default_rng(seed)
    cells = shapely.get_parts(
        shapely.voronoi_polygons(shapely.multipoints(r.random((n, 2))), extend_to=shapely.box(0, 0, 1, 1))
    )
    cells = shapely.intersection(cells, shapely.box(0, 0, 1, 1))
    x, y = shapely.get_coordinates(shapely.centroid(cells)).T
    by, to = ([3, 2], [-76, 39]) if crs == 4326 else (200_000, [400_000, 4_300_000])
    return gpd.GeoDataFrame(
        {
            "income": np.sin(4 * x) + y + r.normal(size=n) * 0.2,
            "rent": np.cos(3 * y) * x + r.normal(size=n) * 0.2,
            "people": r.integers(100, 5000, n),
            "county": np.where(x < 0.5, "west", "east"),
        },
        geometry=shapely.transform(cells, lambda xy: xy * by + to),
        crs=crs,
    )


def line(*points, crs=None):
    return gpd.GeoSeries([shapely.LineString(points)], crs=crs)


def quick(data, columns, k, **options):
    return geoseam.geoseam(data, columns, k, **({"effort": 0.05, "seed": 1} | options))


def numbers(fit):
    """Regions of all places from 0, -1 where there is none."""
    return fit.labels.cat.codes.to_numpy()


def sharing(data):
    """Pairs of places with some length of border in common, by position, worked out one by one."""
    shapes = data.geometry.to_list()
    n = len(shapes)
    return np.array(
        [(i, j) for i in range(n) for j in range(i + 1, n) if shapes[i].intersection(shapes[j]).length > 0]
    ).reshape(-1, 2)


def lists(pairs, n):
    out = [[] for _ in range(n)]
    for a, b in np.asarray(pairs).tolist():
        out[a].append(b)
        out[b].append(a)
    return out


def connected(labels, pairs):
    """Every region in one piece, by growing it from its first place."""
    near = lists(pairs, len(labels))
    for r in set(labels.tolist()) - {-1}:
        places = set(np.flatnonzero(labels == r).tolist())
        reached = new = {min(places)}
        while new:
            new = {j for i in new for j in near[i]} & places - reached
            reached = reached | new
        if reached != places:
            return False
    return True


def left_inside(x, labels, standardize=True):
    """Variation left inside regions, in percent, with columns of equal spread unless told otherwise."""
    z = (x - x.mean(0)) / (x.std(0) if standardize else 1)
    return 100 * sum(((z[labels == r] - z[labels == r].mean(0)) ** 2).sum() for r in np.unique(labels)) / (z**2).sum()
