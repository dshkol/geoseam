# geoSEAM

Divides places on a map into connected regions that are as alike inside as possible. You choose the number of regions, and can set limits on the total weight of each, such as a minimum population.

The name is the search: **s**plit, **e**xchange, **a**nneal, **m**erge.

There is one solver, in C++, and two packages called `geoseam` that hold it: one for [R](r) and one for [Python](python). Both need a C++ compiler to install, and give the same regions for the same data, options and seed on the same machine. Both are checked on macOS, Linux and Windows.

## R

For `sf` objects, in base R, in tidyverse pipelines or with data.table:

```r
# install.packages("remotes")
remotes::install_github("dshkol/geoseam", subdir = "r")
```

```r
library(sf); library(dplyr); library(geoseam)

fit <- philadelphia |>            # 998 census tracts that come with the package
  geoseam(c(income, degree, renters), k = 8, weight = population, min_size = 200000,
          seams = seam(county), na = "omit", islands = "link")

plot(fit)
fit$region      # the region of each tract
st_as_sf(fit)   # the map, with a column .region
summary(fit)    # the fit and its regions
stability(fit)  # which borders come back when the data change a little
```

Names can be in quotes too: `geoseam(tracts, c("income", "rent"), k = 8)`. Those who know broom can use `augment()`, `tidy()` and `glance()`.

![Household income around Philadelphia, with the borders of ten regions](r/man/figures/README-example-1.png)

The [website](https://dshkol.github.io/geoseam/) has the reference and six vignettes: [get started](r/vignettes/geoseam.Rmd), [shape, size and number of regions](r/vignettes/shape-and-size.Rmd), [borders along counties, rivers and earlier regions](r/vignettes/seams.Rmd), [how settled the borders are](r/vignettes/stability.Rmd), [missing values, islands and your own neighbours](r/vignettes/your-data.Rmd), and [how it works and when to use something else](r/vignettes/method.Rmd).

## Python

For GeoPandas. Needs Python 3.12, GeoPandas 1.0 and what comes with it, or later:

```sh
pip install "git+https://github.com/dshkol/geoseam#subdirectory=python"
```

```python
import geoseam
from geoseam import seam

fit = geoseam.geoseam(tracts, ["income", "rent"], k=8, weight="population", min_size=50_000, seams=seam("county"))

tracts["region"] = fit.labels    # a Series on the index of tracts
fit.regions                      # one row per region
fit.summary                      # one row for the fit
```

`geoseam.regions(X, nb, k=12)` does the same for arrays without a map. More in [python/](python/README.md).

## The price of borders

Asked only for places that are alike, the search winds borders around single places to gain a sliver of similarity. So each border has a price, `compactness`. At the default of 0.4, another 1% of neighbouring pairs is split only if that explains at least 0.4 points more of the variation. With 0 only similarity counts, and higher values give simpler shapes. The default is a judgement, a starting point that gave readable maps in our trials, not a derived or best value. Try a few and look at the maps; `compare_options(fit)` in R and `fit.compare_options()` in Python show what the price costs.

Regions are connected through shared edges. `corners` also counts places that touch at a single point, and then a region can hang together at one.

## Very small regions

There is no smallest size by default, so a place unlike its neighbours can become a region of its own. Both packages say so when it happens, and name the regions. Set `min_size` to prevent it: a quarter of the average size is a mild start.

## Borders along existing lines

`seam()` draws borders towards lines people already work with: a column such as the county, or the regions of an earlier year. Its `strength` says how much:

- **Up to 1** borders on the seam get cheaper. At 1, the default, they are free.
- **Around 2** they are clearly preferred, because above 1 a border on the seam is rewarded.
- **From about 4** the reward can shape regions by itself. Look for thin strips along the seam whose places have little in common.
- **`never_cross`** is for lines that no region may cross.

These steps are a rule of thumb from one map, not limits.

### Advanced: rivers and roads

A seam can also be a map layer. Think first about whether the river or road must divide the regions. If so, use `never_cross`, for instance for service areas on two sides of a river with few bridges. As a mere preference it moves borders to the line, which does not make better regions by itself. Keep to a few main lines; a dense network separates nearly everything and guides nothing. Maps often draw a wide river as a polygon, which needs `as = "barrier"` in R and `kind="barrier"` in Python.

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

This is at `effort = 1`, a fixed amount of work, so the same seed gives the same answer. With `seconds` the search stops by the clock instead, and the same seed can give a slightly different answer each time.

## How it searches

It starts from random connected regions and improves them by simulated annealing, with three kinds of change:

- **Exchange:** one place moves to a neighbouring region.
- **Merge:** two neighbouring regions become one.
- **Split:** one region is cut in two, at the best edge of a random spanning tree that favours links between similar places.

The number of regions may be off by one during the search, at a price; the answer always has the number you asked for. Several searches are run, and their answers are then combined. On the real maps, with `v0.1.0`, either splits and merges or the combining was enough for most of the lead below; without both, most of it was lost.

The full description, meant to be enough to rebuild it from, is in [design/algorithm.md](design/algorithm.md).

## How well it does

On 18 real maps of 160 to 10,849 places, each measured twice. Regions were made from one measurement and scored on the other. The lead is how much less variation geoSEAM leaves inside regions, in points of all the variation in the map, with 95% intervals from resampling maps.

| geoSEAM against | First test, `v0.1.0` | Maps ahead | Version 0.2, no price | Maps ahead | Version 0.2, default options | Maps ahead |
|---|--:|--:|--:|--:|--:|--:|
| AZP annealing started from REDCAP, the strongest established variant run | 3.2 [2.0, 4.5] | 17 of 18 | 2.2 [1.4, 3.1] | 17 of 18 | 0.0 [-0.5, 0.5] | 8 of 18 |
| Ward with contiguity | 4.5 [3.2, 5.9] | 17 of 18 | 4.6 [3.3, 5.9] | 17 of 18 | 2.4 [1.5, 3.3] | 17 of 18 |
| SKATER | 8.8 [6.3, 11.4] | 17 of 18 | 8.9 [6.4, 11.4] | 17 of 18 | 6.7 [4.4, 9.1] | 18 of 18 |

- **The first test** is the evidence for maps nobody has seen: the solver was frozen and the pass mark written down before the first run. The solver was developed further after that, so the second shows that the released one has kept its lead.
- **In the second test AZP often ran past its time limit** on the five largest maps, which helped it. [study/results/0.2.0/](study/results/0.2.0/README.md) has the details.
- **The default options** buy simpler shapes with some similarity. They end level with AZP, and separate about 21% of neighbouring pairs instead of 33% on the eight smaller maps where this was counted.
- **The one loss** without a price on borders, deaths in European districts, is the noisiest map.

[study/results/](study/results/README.md) has every map of the first test, the rivals added later, and its limits.

## When to use something else

A lower cost does not show that a region is real. On generated maps with distinct regions hidden under noise, Ward's method agreed better with the true regions than geoSEAM `v0.1.0` did, and longer searches agreed less. Use geoSEAM to **design** regions. To **discover** regions that may exist in noisy data, use Ward's method or a statistical model with a noise term.

## What is borrowed

None of the parts is new.

- Merging two regions and splitting them along a spanning tree: ReCom, from redistricting (DeFord, Duchin and Solomon 2021, [doi:10.1162/99608f92.eb30390f](https://doi.org/10.1162/99608f92.eb30390f)). Martínez-Bernabeu, Flórez-Revuelta and Casado-Díaz (2012) merge and split labour market areas, and combine whole regions of two solutions.
- Overlaying two solutions and searching on the pieces: KaFFPaE, from graph partitioning (Sanders and Schulz 2012).
- Annealing with one place moved at a time: AZP (Openshaw 1977; Openshaw and Rao 1995).

## Formalizing it

Everything here is an experiment, not a proof. If you want to analyse the method, extend it or write it up, please do. The solver is in [core/](core), and [study/](study) rebuilds the test of `v0.1.0`. [design/repository.md](design/repository.md) says how the repository is arranged.

## Who made it

Dmitry Shkolnik directed the project, set its aims and chose the name. The code was written by Claude, Anthropic's AI model, under that direction.
