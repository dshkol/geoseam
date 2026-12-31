# geoSEAM

Divides places on a map into connected regions that are as alike inside as possible. You choose the number of regions, and can set limits on the size of each, such as a minimum population.

It is named after the steps of its search: **s**plit, **e**xchange, **a**nneal, **m**erge. They are explained [below](#how-it-searches).

There is one solver, in C++, and two packages called `geoseam` that hold it: one for [R](r) and one for [Python](python). Both need a C++ compiler to install, and are checked on macOS, Linux and Windows. On the same machine they give the same regions for the same data, neighbours, options and seed. There are two exceptions: a search stopped by the clock (`seconds`), and borders counted by length in longitude and latitude, which the two measure differently.

## R

For `sf` objects, in base R, in tidyverse pipelines or with data.table:

```r
# install.packages("remotes")
remotes::install_github("dshkol/geoseam", subdir = "r")
```

```r
library(sf); library(dplyr); library(geoseam)

fit <- philadelphia |>            # 998 census tracts that come with the package
  geoseam(
    c(income, degree, renters),   # the variables that should be alike inside a region
    k = 8,                        # the number of regions
    weight = population,
    min_size = 200000,            # at least 200,000 people in each
    seams = seam(county),         # borders along county lines where that explains nearly as much
    na = "omit",                  # leave out tracts with missing values
    islands = "link",             # join separate pieces of the map to the nearest place
    seed = 1                      # for the same regions next time
  )

plot(fit)
fit$region      # the region of each tract
st_as_sf(fit)   # the map, with a column .region
summary(fit)    # the fit and its regions
```

Names can be in quotes too: `c("income", "degree", "renters")`. If you know the broom package, `augment()`, `tidy()` and `glance()` work too.

![Household income around Philadelphia, with the borders of the eight regions made above](r/man/figures/README-example-1.png)

The [website](https://dshkol.github.io/geoseam/) has the reference and six vignettes: [get started](https://dshkol.github.io/geoseam/articles/geoseam.html), [shape, size and number of regions](https://dshkol.github.io/geoseam/articles/shape-and-size.html), [borders along counties, rivers and earlier regions](https://dshkol.github.io/geoseam/articles/seams.html), [how settled the borders are](https://dshkol.github.io/geoseam/articles/stability.html), [missing values, islands and your own neighbours](https://dshkol.github.io/geoseam/articles/your-data.html), and [how it works and when to use something else](https://dshkol.github.io/geoseam/articles/method.html).

## Python

For GeoPandas. Needs Python 3.12, GeoPandas 1.0 and what comes with it, or later:

```sh
pip install "git+https://github.com/dshkol/geoseam#subdirectory=python"
```

```python
import geopandas
import geoseam
from geoseam import seam

tracts = geopandas.read_file("tracts.gpkg")   # your map: a row for each place, with these columns

fit = geoseam.geoseam(tracts, ["income", "rent"], k=8, weight="population", min_size=50_000, seams=seam("county"))

tracts["region"] = fit.labels    # a Series on the index of tracts
fit.regions                      # one row per region
fit.summary                      # one row for the fit
```

`geoseam.regions(X, nb, k=12)` does the same without a map, from an array of values `X` with a row for each place and the neighbours `nb` of each. [quickstart.py](python/examples/quickstart.py) runs as it is, on a made-up map. More in [python/](python/README.md).

## Simple borders and compact regions

Asked only for places that are alike, the search winds borders around single places to gain a sliver of similarity. **Border complexity** measures that: it is the share of all pairs of neighbouring places that a border between regions separates. Here are 16 squares in two regions of eight:

```
straight        winding
1 1 2 2         1 1 2 2
1 1 2 2         1 2 2 2
1 1 2 2         1 1 1 2
1 1 2 2         1 1 2 2

4 of 24 pairs   8 of 24 pairs
17%             33%
```

- **`simplicity`** sets how strongly border complexity is kept down. At the default of 0.4, one more percentage point of it has to explain at least 0.4 points more of the variation between places, out of 100. With 0 only similarity counts, and higher values give simpler borders. The default is a judgement that gave readable maps in our trials, not a derived or best value.
- **`compactness`** keeps the places of a region close together. A region with simple borders can still be long, or wrap around others. It is 0 unless you ask for it, because it can give up a lot of similarity. Start at 0.5.

Try a few values and look at the maps. `compare_options(fit)` in R and `fit.compare_options()` in Python show how much each option gives up. [More on both, with maps](https://dshkol.github.io/geoseam/articles/shape-and-size.html).

Regions are connected through shared edges. `corners = TRUE` also counts places that touch at a single point, and then a region can be connected through nothing more than a corner.

## Very small regions

There is no smallest size by default, so a place unlike its neighbours can become a region of its own. Both packages name very small regions: those below a tenth of the average size, and single places if regions have four or more on average. To prevent them set `min_size`; a quarter of the average size is a mild start. Any `min_size`, also 0, turns the message off.

## Borders along existing lines

`seam()` makes borders follow lines people already work with where it can: a column such as the county, or the regions of an earlier year. Its `strength` says how much:

- **At 0** the line makes no difference.
- **At 1**, the default, the search does not hold borders along the line against a division: it keeps only the other borders simple. (The border complexity it reports still counts them all.)
- **Around 2** the line is clearly preferred, because borders along it count in a division's favour.
- **From about 4** the line can outweigh the data. Look for thin strips along the line whose places have little in common.
- **`never_cross`** is for lines that no region may cross.

These steps are a rule of thumb from one map, not limits. A preferred line needs a `simplicity` above 0, since it is an exception to keeping borders simple. `never_cross` works without.

### Advanced: rivers and roads

A seam can also be a map layer. Think first about whether the river or road must divide the regions. If so, use `never_cross`, for instance for service areas on two sides of a river with few bridges. A preference only moves borders towards the line, and the regions will usually explain a little less. Keep to a few main lines; a dense network separates nearly everything and guides nothing. Maps often draw a wide river as a polygon, which needs `as = "barrier"` in R and `kind="barrier"` in Python.

## How long it searches

Whole calls of `geoseam()` in R, timed with [bench](https://bench.r-lib.org) on generated maps with six variables:

```r
fit <- function(cores) geoseam(map, V1:V6, k = 10, min_size = 0, seed = 1, cores = cores)$region

bench::mark(`1 core` = fit(1), `2 cores` = fit(2), `4 cores` = fit(4), iterations = 5, check = TRUE)
```

| Places | 1 core | 2 cores, the default | 4 cores |
|--:|--:|--:|--:|
| 100 | 0.98 s | 0.52 s | 0.29 s |
| 500 | 4.20 s | 2.23 s | 1.25 s |
| 1,000 | 5.87 s | 3.13 s | 1.73 s |
| 3,000 | 12.66 s | 6.86 s | 3.83 s |

Medians of 5 runs, which differ by less than 3%, on an Apple M4 Pro with R 4.5.0. Two cores are 1.9 times as fast as one, and four 3.3 to 3.4 times. With `check = TRUE` bench stops if the results differ, so the regions are the same with any of these numbers of cores. [study/speed/](study/speed) has the script and every run; `Rscript study/speed/bench.R` repeats it on your computer in about four minutes.

This is at `effort = 1`, the default. Half the `effort` takes about half the time, and finds slightly worse regions on average. It is a fixed amount of work, so the same seed gives the same answer. With `seconds` the search stops by the clock instead, and the same seed can give a slightly different answer each time.

## How it searches

It starts from random connected regions and improves them step by step, with three kinds of change:

- **Exchange:** one place moves to a neighbouring region.
- **Merge:** two neighbouring regions become one.
- **Split:** one region is cut in two, where a random tree that links its places, preferably similar ones, is best cut.

**Annealing** means that a change for the worse is sometimes accepted, often at first and hardly ever at the end, so the search can leave a mediocre answer behind. The number of regions may be off by one along the way; the answer always has the number you asked for. Several searches are run, and their answers are then combined.

The full description, meant to be enough to rebuild it from, is in [design/algorithm.md](design/algorithm.md).

## How well it does

A good set of regions puts places that are alike together. The score used here is how much of the variation between places the regions explain. It is 0 if knowing a place's region tells you nothing about the place, and 100 if all places within each region are the same. The packages report it as `variance_explained`.

Here is the city of Philadelphia in eight regions, made from the income, education and share of renters of its census tracts. SKATER is a widely used method for the same task. The lower the border complexity, the simpler the borders. The colour is the income of the median tract in each region. Here the regions are scored on the data they were made from.

![Philadelphia in eight regions by three methods. SKATER explains 56% of the variation, geoSEAM 66% with its default options and 67% on similarity only, where its borders wind more.](docs/articles/method_files/figure-html/three-maps-1.png)

On 18 real maps, from crime in Chicago to rainfall around the world, the regions were scored on data they were *not* made from. Each map has two sets of measurements of the same places, for example from two years. Regions were made from one set and scored on the other, then the other way round. That way a method gets no credit for following chance differences that are gone the next time.

| Method | How it makes regions | Average score |
|---|---|--:|
| geoSEAM, similarity only (`simplicity = 0`) | | 56.7 |
| geoSEAM, default options | | 54.5 |
| AZP, from GeoDa | moves places between regions, one at a time | 54.5 |
| Ward's method, from scikit-learn | joins two neighbouring regions, over and over, each time those that lose the least variance explained | 52.6 |
| SKATER, from GeoDa | links all places in a tree and cuts it | 48.8 |

All of them make connected regions. Each map was divided three times, into 8 regions, into 20, and into one for every 50 places, and the score is the average. AZP gave no answer in 8 of the 104 cases, all on large maps, and the averages use the 96 that every method finished.

- **If only similarity counts,** geoSEAM scored higher than each of the other three on 17 of the 18 maps.
- **With the default options** it scores the same as AZP, the best of the others, with simpler borders: their complexity is 21%, and that of AZP 33%. Complexity was compared afterwards, on the eight maps of up to 700 places.
- **SKATER and Ward's method** are quicker, and good for a first look. For 1,000 places they take a fraction of a second, and geoSEAM about 3 seconds. SKATER also has the simplest borders, and the lowest score.

These maps were not new to geoSEAM: it was developed further after a first test on them. In that first test, when they were new, an early version led AZP by 3.2 points, Ward's method by 4.5 and SKATER by 8.8, on similarity only. [How the test was done, every result, and what it does not show](study/results/0.2.0/README.md).

## When to use something else

Use geoSEAM to **design** regions: sales areas, study areas, reporting units. A high score does not show that the regions exist in the world. To **discover** regions hidden in noisy data, use a statistical model with a term for noise, which can also say that there are none. On 20 made-up maps of one kind, each with twelve true regions under noise, geoSEAM came closer to them than Ward's method and SKATER with its default options, and less close than both on similarity only.

## What is borrowed

None of the parts is new.

- Merging two regions and splitting them along a spanning tree: ReCom, from redistricting (DeFord, Duchin and Solomon 2021, [doi:10.1162/99608f92.eb30390f](https://doi.org/10.1162/99608f92.eb30390f)). Martínez-Bernabeu, Flórez-Revuelta and Casado-Díaz (2012) merge and split labour market areas, and combine whole regions of two solutions.
- Overlaying two solutions and searching on the pieces: KaFFPaE, from graph partitioning (Sanders and Schulz 2012).
- Annealing with one place moved at a time: AZP (Openshaw 1977; Openshaw and Rao 1995).
- Measuring how compact a district is by how far its people live from its middle: from redistricting (Weaver and Hess 1963, [doi:10.2307/794769](https://doi.org/10.2307/794769)).

## Formalizing it

Everything here is an experiment, not a proof. If you want to analyse the method, extend it or write it up, please do. The solver is in [core/](core), and [study/](study) has the tests on real maps. [design/repository.md](design/repository.md) says how the repository is arranged.

## Who made it

Dmitry Shkolnik directed the project, set its aims and chose the name. The code was written by Claude, Anthropic's AI model, under that direction.
