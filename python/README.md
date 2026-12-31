# geoseam for Python

Divides a map into connected regions of similar places, for people who work in GeoPandas. The same solver and the same options as the R package.

```sh
pip install "git+https://github.com/dshkol/geoseam#subdirectory=python"   # needs a C++ compiler
```

It needs Python 3.12, NumPy 2.0, pandas 2.2.2, GeoPandas 1.0 and Shapely 2.0.5, or later. `fit.plot()` also needs matplotlib.

```python
import geopandas
import geoseam
from geoseam import seam

tracts = geopandas.read_file("tracts.gpkg")   # your map: a row for each place, with these columns

fit = geoseam.geoseam(
    tracts, ["income", "rent"], k=8, weight="population", min_size=50_000,
    seams=seam("county"), seed=1,
)

tracts["region"] = fit.labels    # a categorical Series on the index of tracts
fit.regions                      # GeoDataFrame with one row per region
fit.summary                      # DataFrame with one row for the fit
fit.seams                        # DataFrame with one row per seam
fit.compare_options()            # what each option gives up
fit.plot()

settled = fit.stability()        # how settled each border and each place is; draws the regions 50 times more
settled.plot()                   # or settled.plot("borders")
```

[examples/quickstart.py](https://github.com/dshkol/geoseam/blob/main/python/examples/quickstart.py) runs as it is. `help(geoseam.geoseam)` and `help(geoseam.seam)` have every option. The code on the [website](https://dshkol.github.io/geoseam/) is in R, but its maps show what the same options do here: [shape and size](https://dshkol.github.io/geoseam/articles/shape-and-size.html), [seams](https://dshkol.github.io/geoseam/articles/seams.html), [stability](https://dshkol.github.io/geoseam/articles/stability.html).

## What the options do

- **`simplicity`** keeps borders from winding. It works on *border complexity*, the share of all pairs of neighbouring places that a border between regions separates. At the default of 0.4, one more percentage point of it has to explain at least 0.4 points more of the variation. With 0 only similarity counts, and higher values give simpler borders. The default is a judgement, a starting point that gave readable maps in our trials, not a derived or best value. Try a few and look at the maps.
- **`compactness`** keeps regions from sprawling: being long, or wrapping around others. It is 0 unless you ask for it, because it can give up a lot of similarity. Start at 0.5.
- **`min_size`** and **`max_size`** count places, or the units of `weight`, such as people. There is no smallest size by default, so a place unlike its neighbours can become a region of its own. A warning names very small regions. `min_size` sets the least a region may hold, and any value, also 0, turns the warning off.
- **`seams`** draw borders towards lines people already work with: a column such as the county, or the regions of an earlier year. With `never_cross=True` no region lies on both sides. The [main README](https://github.com/dshkol/geoseam/blob/main/README.md#borders-along-existing-lines) says how strong to make them, and what to know about rivers and roads.
- **`corners=True`** counts places that touch only at a corner as neighbours too.
- **`nb`** gives the neighbours, if they are not those that share an edge: a libpysal `Graph` or `W`, a dict, a list with the neighbours of each place, pairs of positions, a square array or a SciPy sparse matrix. Names are matched to the index of the data.
- **`islands="link"`** joins separate pieces of the map to the nearest place, and **`na="omit"`** leaves out places with missing values.

The search stops after a fixed amount of work, so the same `seed` gives the same regions on the same installation. `effort=1` takes about 0.5 seconds for 100 places and 3.1 for 1,000 on two processor cores, the default ([measured with the R package](https://github.com/dshkol/geoseam#how-long-it-searches), which has the same solver); lower it while exploring. `cores` sets the number and does not change the regions. Without a seed a new one is drawn, and `fit.seed` has it.

What is wrong with the data is a `GeoseamError`, which is a `ValueError`. If no division meets the conditions, or none was found, it is a `NoDivision`. A `GeoseamWarning` says what was changed so that the map could be divided, such as links to islands.

## How settled the regions are

Some borders hardly depend on the last digits of the data, and others could as well run one place further. `fit.stability()` draws the regions again many times, each time with a little noise added to the data, and counts how often every border comes back and every place stays in its region.

```python
settled = fit.stability(noise=0.25, times=50, seed=1)

settled.places     # per place: how often it stays, and the region it is in most often otherwise
settled.borders    # GeoDataFrame, one line per border: in how many redraws it is there
tracts.join(settled.places[["stays", "runner_up"]])
```

It takes about as long as 50 fits: under a minute for 200 places, several minutes for 3,000. It says so beforehand when that is more than half a minute, and shows the time left. The shares are percents of redraws at the noise you choose, and not the chance that a border is right. If the data come with standard errors, give those as `noise`, in a DataFrame with a column for each variable; a margin of error from the American Community Survey is 1.645 standard errors.

## Regions within groups

Make a fit for each group, and put the results together:

```python
import pandas as pd

fits = {county: geoseam.geoseam(part, ["income", "rent"], k=3, seed=1) for county, part in tracts.groupby("county")}

tracts["region"] = pd.concat([f"{county} " + fit.labels.astype(str) for county, fit in fits.items()])
regions = pd.concat({county: fit.regions for county, fit in fits.items()}, names=["county"])
```

The index of `tracts` must not have repeats, because the regions go back by it.

## Without a map

```python
labels = geoseam.regions(X, nb, k=12)     # NumPy array, regions from 0
geoseam.variance_explained(X, labels)        # % of the variation the regions explain
geoseam.variance_explained(X_again, labels)  # the same regions, judged on a second measurement of the same places
geoseam.check(nb, labels, k=12)           # what is wrong with a set of regions; empty if nothing
```

`X` has one row per place and one column per variable. `regions()` takes the options of `geoseam()` that need no shapes.

## The same answers as R

On the same machine, the same data, neighbours, options and seed give the same regions as the R package. There are two exceptions: a search stopped by the clock (`seconds`), and `border="length"` in longitude and latitude, where lengths are measured on the ellipsoid here and on the sphere in R.

## Tests

```sh
pip install --group python/pyproject.toml:test      # pip 25.1 or later
python -m pytest python/tests
```
