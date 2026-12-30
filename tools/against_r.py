"""The same options in Python and R, which should give the same regions: the first check of design/python-design.md.

    python tools/against_r.py                    # a generated map, in metres and in degrees
    python tools/against_r.py tracts.gpkg --variables a1,a2 --group county --weight people

Needs both packages installed. R_LIBS says where R finds its own. For each set of options it compares the regions, and
everything handed to the core: values, pairs, what each border counts, and weights, which may differ by 1e-9 at most. The exception is
border='length' in degrees, measured on the ellipsoid here and on the sphere in R."""

import argparse
import subprocess
import sys
import tempfile
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import geopandas as gpd
import numpy as np
import shapely

import geoseam
from geoseam import seam


def generated(crs: int) -> gpd.GeoDataFrame:
    """400 irregular places in four counties, one of them on an island, with some values missing."""
    r = np.random.default_rng(8)
    at = r.random((400, 2))
    cells = shapely.get_parts(shapely.voronoi_polygons(shapely.multipoints(at), extend_to=shapely.box(0, 0, 1, 1)))
    cells = shapely.intersection(cells, shapely.box(0, 0, 1, 1))
    x, y = shapely.get_coordinates(shapely.centroid(cells)).T
    county = np.where(x < 0.45, "a", np.where(y < 0.5, "b", "c")).astype(object)
    county[(x > 0.8) & (y > 0.7)] = "d"
    sea = shapely.LineString([(0.75, 1.1), (0.78, 0.68), (1.1, 0.66)]).buffer(0.03)
    values = np.column_stack([np.sin(4 * x) + y, np.cos(5 * y) * x, x * y]) + r.normal(size=(400, 3)) * 0.3
    values[r.choice(400, 12, replace=False), 0] = np.nan
    if crs == 4326:
        cells = shapely.transform(cells, lambda xy: xy * [3, 2] + [-76, 39])
        sea = shapely.transform(sea, lambda xy: xy * [3, 2] + [-76, 39])
    else:
        cells = shapely.transform(cells, lambda xy: xy * 250_000 + [400_000, 4_300_000])
        sea = shapely.transform(sea, lambda xy: xy * 250_000 + [400_000, 4_300_000])
    data = gpd.GeoDataFrame(
        {
            "v1": values[:, 0],
            "v2": values[:, 1],
            "v3": values[:, 2],
            "group": county,
            "weight": r.integers(1, 90, 400).astype(float),
        },
        geometry=cells,
        crs=crs,
    )
    return data[~data.intersects(sea)].reset_index(drop=True)


def layers(places: gpd.GeoDataFrame) -> tuple[gpd.GeoDataFrame, gpd.GeoDataFrame]:
    """The outlines of the groups, a little off as real layers are: as areas, and as lines in another CRS."""
    left, _, right, _ = places.total_bounds
    unit = (right - left) / np.sqrt(len(places))
    areas = places[["group", "geometry"]].dissolve("group").reset_index()
    areas["geometry"] = areas.simplify(unit / 10).translate(unit / 20, unit / 30)
    groups = areas.geometry.array
    pairs = [(i, j) for i in range(len(groups)) for j in range(i)]
    shared = [shapely.boundary(groups[i]).intersection(shapely.buffer(groups[j], unit / 50)) for i, j in pairs]
    lines = gpd.GeoDataFrame(geometry=[s for s in shared if s.length > 0], crs=places.crs)
    return areas, lines.to_crs(3857 if places.crs.is_geographic else 4326)


def cases(areas: gpd.GeoDataFrame, lines: gpd.GeoDataFrame, few: float) -> dict[str, dict]:
    """The same as in against_r.R."""
    return {
        "defaults": {},
        "simplicity 0": dict(simplicity=0),
        "range of k, weight, min_size": dict(k=(4, 10), weight="weight", min_size=few),
        "column, strength 0.5": dict(seams=seam("group", 0.5)),
        "column, strength 2": dict(seams=seam("group", 2)),
        "column, strength 4": dict(seams=seam("group", 4)),
        "lines": dict(seams=seam(lines, 2)),
        "areas": dict(seams=seam(areas, 2)),
        "column, never crossed": dict(seams=seam("group", never_cross=True)),
        "lines, never crossed": dict(seams=seam(lines, never_cross=True)),
        "areas, never crossed": dict(seams=seam(areas, never_cross=True)),
        "border length": dict(border="length"),
        "all at once": dict(border="length", min_size=5, seams=[seam("group", 0.5), seam(lines, 3)], simplicity=0.8),
        "not standardized": dict(standardize=False),
        "corners": dict(corners=True),
        "k 20": dict(k=20),
        "compactness 1": dict(compactness=1),
        "compactness 3, simplicity 0": dict(compactness=3, simplicity=0),
    }


def handed_over(fit: geoseam.Fit, settled: geoseam.Stability) -> dict[str, np.ndarray]:
    p = fit._problem
    values, whole_of = p.core_values()
    free = ~p.marks[:, p.never_cross].any(axis=1)
    return {
        "pairs": p.pairs[free].ravel() + 1.0,
        "values": values.ravel(),
        "prices": p.prices()[free] / whole_of,
        "weight": np.empty(0) if p.weight is None else p.weight,
        "labels": fit.labels.cat.codes.to_numpy() + 1.0,
        "stability": np.concatenate([settled._held.ravel(), settled._split]).astype(float),
    }


def compare(name: str, places: gpd.GeoDataFrame, variables: list[str], effort: float, jobs: int) -> bool:
    print(f"\n{name}: {len(places)} places, {int(places[variables].isna().any(axis=1).sum())} with missing values")
    areas, lines = layers(places)
    few = float(np.floor(places["weight"].sum() / 20))
    good = True
    with tempfile.TemporaryDirectory() as d:
        file = Path(d) / "map.gpkg"
        for layer, frame in {"places": places, "areas": areas, "lines": lines}.items():
            frame.to_file(file, layer=layer)
        # From the file in both languages, so that both read the same numbers.
        places, areas, lines = (gpd.read_file(file, layer=v) for v in ("places", "areas", "lines"))
        here = Path(__file__).with_suffix(".R")
        r = subprocess.Popen(["Rscript", here, d, ",".join(variables), str(few), str(effort), str(jobs)])

        def run(options: dict) -> geoseam.Fit:
            return geoseam.geoseam(places, variables, **(dict(k=8, na="omit", islands="link", effort=effort, seed=1) | options))

        def again(fit: geoseam.Fit) -> geoseam.Stability:
            return fit.stability(times=3, effort=effort / 3, seed=2, progress=False)

        options = cases(areas, lines, few)
        with warnings.catch_warnings(), ThreadPoolExecutor(jobs) as pool:
            warnings.simplefilter("ignore", geoseam.GeoseamWarning)
            fits = dict(zip(options, pool.map(run, options.values()), strict=True))
            settled = dict(zip(options, pool.map(again, fits.values()), strict=True))
        if r.wait():
            sys.exit("R failed")
        for case, fit in fits.items():
            ours = handed_over(fit, settled[case])
            theirs = {part: np.fromfile(Path(d) / f"{case}.{part}") for part in ours}
            same = all(np.array_equal(ours[part], theirs[part]) for part in ("labels", "stability"))
            off = {part: _difference(ours[part], theirs[part]) for part in ("pairs", "values", "prices", "weight")}
            globe = places.crs.is_geographic and options[case].get("border") == "length"
            fault = any(v > 1e-9 for part, v in off.items() if not (globe and part == "prices")) or not (same or globe)
            good &= not fault
            said = ", ".join(f"{part} {v:.1g}" for part, v in off.items() if v > 0) or "identical"
            other = np.mean(ours["labels"] != theirs["labels"]) if ours["labels"].shape == theirs["labels"].shape else 1
            regions = "and stability the same" if same else f"differ for {other:.1%} of places, or in stability"
            print(f"  {'FAULT' if fault else 'ok   '} {case:30s} regions {regions}; to the core: {said}")
    return good


def _difference(a: np.ndarray, b: np.ndarray) -> float:
    return np.inf if a.shape != b.shape else float(np.abs(a - b).max(initial=0))


def main() -> None:
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("map", nargs="?")
    a.add_argument("--variables")
    a.add_argument("--group", default="group")
    a.add_argument("--weight", default="weight")
    a.add_argument("--effort", type=float, default=0.2)
    a.add_argument("--jobs", type=int, default=4, help="searches at once, in each language")
    a = a.parse_args()
    if a.map:
        places = gpd.read_file(a.map).rename(columns={a.group: "group", a.weight: "weight"})
        good = compare(Path(a.map).stem, places, a.variables.split(","), a.effort, a.jobs)
    else:
        maps = {"Generated, in metres": generated(32618), "Generated, in degrees": generated(4326)}
        good = min([compare(name, m, ["v1", "v2", "v3"], a.effort, a.jobs) for name, m in maps.items()])
    print("\nAll the same." if good else "\nPython and R differ.")
    sys.exit(not good)


if __name__ == "__main__":
    main()
