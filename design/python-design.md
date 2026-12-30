# The Python package

The same regions as the R package, for people who work in GeoPandas. [library-design.md](library-design.md) says what every option means; this file says only what is different or particular to Python. Where neither says, the R code in `r/R/` decides.

## What it fits into

| | Decision | Why |
|---|---|---|
| Places | GeoPandas GeoDataFrame; a pandas DataFrame when `nb` is given | It is to Python what sf is to R |
| Shapes | Shapely 2, on whole arrays, never a loop over geometries | |
| Neighbours | libpysal `Graph` and `W`, or plain Python and NumPy forms | Recognised by what they offer; libpysal is not required |
| Required | Python 3.12, NumPy 2.0, pandas 2.2.2, GeoPandas 1.0, Shapely 2.0.5, or later | On 28 December 2026 the current NumPy, pyproj, libpysal and spopt all need Python 3.12. The third digits are the first releases that work with NumPy 2 |
| Optional | matplotlib, for `fit.plot()` | |
| Calling the core | nanobind, built with scikit-build-core and CMake | From Python 3.12 one build per system serves every later Python |
| Left out | Polars, DuckDB, GeoArrow, a scikit-learn class | Users convert to GeoPandas; scikit-learn expects a plain table of numbers |

SciPy is dropped as a requirement; its sparse matrices are still accepted as neighbours.

## As a user meets it

```python
import geoseam
from geoseam import seam

fit = geoseam.geoseam(
    tracts, ["income", "rent"], k=8, min_size=20,
    seams=[seam("county", strength=2), seam(rivers)], seed=1,
)

tracts["region"] = fit.labels          # a Series on the index of tracts
fit.regions                            # GeoDataFrame, one row per region
fit.summary                            # DataFrame with one row, as glance() in R
fit.seams                              # DataFrame, one row per seam: pairs marked, pairs used
fit.compare_options()
fit.stability()                        # places, borders, summary, plot(); see library-design.md
fit.plot()

tracts.pipe(geoseam.geoseam, ["income", "rent"], k=8).regions
```

**`geoseam(data, columns, k, *, weight, min_size, max_size, simplicity=0.4, compactness=0, border="count", seams, nb, islands="error", na="error", standardize=True, effort=1, seconds, seed, cores=2)`**. Names, defaults and meaning are those of R. After `k` everything is by name.
- `data` is never changed, and nothing is added to it.
- `columns`: a name or a list of names. Geometry columns, active or not, are passed over, so that `columns=tracts.columns` works on a table of numbers; a missing, repeated or non-numeric column is an error that names it. Nullable and Arrow-backed pandas columns work.
- `k`: a number or `(fewest, most)`.
- `weight`: a column name, or values. A Series is matched by its index and must have a value for every place in `data`; others in it are passed over, as pandas does. With repeats in the index it must be the same index, in the same order. An array goes by position.
- `seed`: a whole number, a NumPy `Generator`, or None for a new one each time. The seed used is in `fit.seed` and in the printed fit, so that any fit can be repeated. A seed is at most 2**53, as in R, so that it can be repeated there too. NumPy's old global seed is not consulted.

**`seam(x, strength=1, never_cross=False, kind="auto", name=None)`**
- `x`: a column name, values (as for `weight`), a GeoDataFrame or a GeoSeries.
- `kind` is R's `as`, which is a reserved word in Python: `"auto"`, `"areas"`, `"barrier"`.
- `name` is for the tables and messages, since Python cannot see what the user called the layer. Default: the column, the name of the Series, or `layer 1`, `layer 2`. A GeoSeries called `geometry`, as GeoPandas calls them all, counts as a layer without a name; arrays without one are `values 1`, `values 2`. A name that comes twice gets a number.
- Parts of a layer too far away to have coordinates in the CRS of the data are left out, with a warning. R drops such points without a word.

**`nb`**: a libpysal `Graph` or `W`, a dict, a list with the neighbours of each place, pairs of positions, a square array or a SciPy sparse matrix.
- Where it has names (`Graph`, `W`, dict): if they are the index of `data`, they are matched by it, in any order. Else, if they are 0 to n - 1, they are positions. Else an error that shows a few that do not match. If both hold but disagree, the index wins.
- Weights in it are ignored, except that a stored zero is no link and a missing one is an error.
- The names must be all of the places in `data` and no others. A place without neighbours has an empty entry.
- What can be read in two ways is an error that says how to settle it: a plain list of n entries of two numbers each, and a pandas Series or DataFrame.

**The fit**
- `labels`: a categorical Series, with regions 1 to k in order of first appearance as in R, missing where a place was left out, named `region`, with the index of `data` also when that has repeats. Categorical, so that `plot(column="region")` gives a discrete legend.
- Every table is a new one, and later changes to `data` do not reach the fit.
- `regions`: indexed by region, categorical as in `labels` so that the two can be merged, with `places`, `size`, `variation`, the mean of each variable, and the outline, under the geometry column's own name and with the CRS. A DataFrame if there is no geometry. A variable called as one of these, or `region`, is an error that says to rename it.
- `summary`: `k`, `variance_explained`, `border_complexity`, `sprawl`, `along_seams`, so that several fits can be stacked with `pd.concat`.
- Printing it says what R says.

**Regions within groups** need no function of their own: a documented recipe with `groupby`, tested on pandas 2.2 and 3.

**`regions(X, nb, k, ...)`** stays for arrays without a map: the same options without geometry, layers or lengths, and the same defaults. `xy` gives the locations that `compactness` needs. It returns a NumPy array counting from 0, as arrays do, with -1 for places left out by `na="omit"`. Separate pieces are always an error, because there is no map to link them on. `variance_explained()`, for any regions and data, and `check()` stay. The old names `weights`, `lower`, `upper` become `weight`, `min_size`, `max_size`; nothing has been released, so nothing old is kept. `study/benchmark/run.py` then asks for `simplicity=0`, which is what it tested, and catches `NoDivision` where it caught a RuntimeError.

**Errors and warnings.** `GeoseamError`, a ValueError, for anything wrong with what was given; `NoDivision`, one of them, when no answer exists, also because `never_cross` leaves too many or too small areas, or none was found. What R tells in passing (places linked, places outside a layer, a seam that marks nothing) is a `GeoseamWarning`. They name places by the index of `data`, not by position, and variables by name, then say what to do.

**While it runs.** Other Python threads go on, calls may run side by side, and Ctrl-C stops the search within a second and raises KeyboardInterrupt. Meant for Windows too, but not tested there.

## The same answers as R
The rules for neighbours, areas, barriers, links and prices are R's, worked out on the coordinates as they stand. Values are centred and scaled with sums taken in the same order as in R, because a difference in the last digit can change which regions a search ends in. Pairs go to the core in the same order, so the same data, options and seed should give the same regions in both languages on one machine. One known difference: shared border lengths in longitude and latitude are measured on the ellipsoid here and on the sphere in R.

## Build and layout
- `python/src/geoseam/`: `_fit.py`, `_seams.py`, `_neighbours.py`, `_arrays.py` or similar, and `py.typed`. Type hints and docstrings on everything public.
- `python/src/geoseam/_core.cpp` is the only file that knows both Python and the core, as `glue.cpp` is in R. `python/core/src/` is the copy of the core. The command line is no longer copied: it stays in `core/cli/` for the lab and the benchmark, and its tests move to `core/tests/`.
- `-O2`, as R builds its copy, and nothing that depends on the machine.
- One version, in `_version.py`, equal to R's; the build reads it from there.
- Development tools in `[dependency-groups]`; ruff for format and style. The type hints pass mypy.
- A wheel built from the source archive alone, away from the repository, works. Building wheels for release comes later, with cibuildwheel.

## Checks fixed before building
1. **Against R, same seed:** the same regions from both packages on the tracts of Philadelphia and on a generated map, for: the defaults; `simplicity=0`; `compactness` with and without it; a range of k with `weight` and `min_size`; a county column at strength 0.5, 2 and 4; county lines as a layer; polygons as areas; `never_cross` with `islands="link"`; `border="length"`; missing values left out. Where regions differ, what was handed to the core is compared, and differences above 1e-9 are faults. (`tools/against_r.py`; the generated maps also in `tools/check.sh`.)
2. **Repeatable:** the same seed ten times, with the machine loaded, and with two threads at once.
3. **Every answer listed** on small maps (existing test) through both `geoseam()` and `regions()`.
4. **The contract above:** a test for each line, with a range index, text index, shuffled index, repeated index, another geometry name, no CRS, longitude and latitude.
5. **Neighbours:** every form gives the same pairs, including `Graph` and `W` with names in another order than the data.
6. **Interrupt:** Ctrl-C during a long search stops within a second and leaves Python usable.
7. **Overhead:** for the 933 Philadelphia tracts, everything outside the core takes under half a second without layers, and under one with county lines.
8. **Systems:** macOS here; Linux and Windows on GitHub, also with the oldest versions named above.
