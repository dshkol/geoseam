# geoSEAM

Divides places on a map into connected regions that are as alike inside as possible. You choose the number of regions, and can set limits on the total weight of each, such as a minimum population.

The name is the search: **s**plit, **e**xchange, **a**nneal, **m**erge.

There is one solver, in C++, and two packages called `geoseam` that hold it: one for [R](r) and one for [Python](python). Both need a C++ compiler to install, and give the same regions for the same data, options and seed on the same machine. Both are checked on macOS, Linux and Windows.

## R

For `sf` objects in tidyverse pipelines. Needs only sf and packages that come with the tidyverse:

```r
# install.packages("remotes")
remotes::install_github("dshkol/geoseam", subdir = "r")
```

```r
library(sf); library(dplyr); library(geoseam)

fit <- philadelphia |>            # 998 census tracts that come with the package
  geoseam(c(income, degree, renters), k = 8, weight = population, min_size = 200000,
          seams = seam(county), na = "omit", islands = "link")

augment(fit)    # the tracts, with a column .region
tidy(fit)       # one row per region
glance(fit)     # one row for the fit
stability(fit)  # which borders come back when the data change a little
```

![Household income around Philadelphia, with the borders of ten regions](r/man/figures/README-example-1.png)

Vignettes: [get started](r/vignettes/geoseam.Rmd), [shape, size and number of regions](r/vignettes/shape-and-size.Rmd), [borders along counties, rivers and earlier regions](r/vignettes/seams.Rmd), [how settled the borders are](r/vignettes/stability.Rmd), [missing values, islands and your own neighbours](r/vignettes/your-data.Rmd), and [how it works and when to use something else](r/vignettes/method.Rmd).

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

The search stops after a fixed amount of work, so the same seed gives the same answer. On a recent laptop `effort = 1` takes under a second for 100 places, about 2.5 for 500, 3 for 1,000 and 6.5 for 3,000. That is with two processor cores, the default. `cores` sets the number: one core takes nearly twice as long, four a little over half as long, and the regions are the same. With `seconds` it stops by the clock instead, and the same seed can give a slightly different answer each time.

## How it searches

It starts from random connected regions and improves them by simulated annealing, with three kinds of change:

- **Exchange:** one place moves to a neighbouring region.
- **Merge:** two neighbouring regions become one.
- **Split:** one region is cut in two, at the best edge of a random spanning tree that favours links between similar places.

The number of regions may be off by one during the search, at a price; the answer always has the number you asked for. Several searches are run, and their answers are then combined. On the real maps, with `v0.1.0`, combining added little once splits and merges were in place, and splits and merges added little once answers were combined. Without both, most of the lead below was lost.

The full description, meant to be enough to rebuild it from, is in [docs/algorithm.md](docs/algorithm.md).

## Results of v0.1.0

Everything in this section was measured on the frozen tag `v0.1.0` and has not been measured again since. The solver on this branch differs from it: confirmed faults are fixed, answers are combined by overlaying them only (the pool of all regions seen, and the exact cover made from it, are gone), and the search can be given an amount of work instead of a time. Seams were not part of the test, and borders had no price, so the table does not show what the default of `compactness = 0.4` in both packages gives.

On 18 real maps of 160 to 10,849 places, each measured twice. Regions were made from one measurement and scored on the other, with equal time for every method. The solver was frozen and the pass mark written down before the first run.

| geoSEAM against | Less variation left inside regions | Maps where geoSEAM is ahead |
|---|--:|--:|
| AZP annealing started from REDCAP, the strongest established variant run | 8% [5, 12] | 17 of 18 |
| Ward with contiguity | 12% [8, 15] | 17 of 18 |
| SKATER | 21% [15, 27] | 17 of 18 |

Brackets are 95% intervals from resampling maps. The one loss, deaths in European districts, is the noisiest map. [study/results/](study/results/README.md) has every map, the rivals added later, and the limits of the test.

## When to use something else

A lower cost does not show that a region is real. On generated maps with distinct regions hidden under noise, Ward's method agreed better with the true regions than geoSEAM `v0.1.0` did, and longer searches agreed less. Use geoSEAM to **design** regions. To **discover** regions that may exist in noisy data, use Ward's method or a statistical model with a noise term.

## What is borrowed

None of the parts is new.

- Merging two regions and splitting them along a spanning tree: ReCom, from redistricting (DeFord, Duchin and Solomon 2021, [doi:10.1162/99608f92.eb30390f](https://doi.org/10.1162/99608f92.eb30390f)). Martínez-Bernabeu, Flórez-Revuelta and Casado-Díaz (2012) merge and split labour market areas, and combine whole regions of two solutions.
- Overlaying two solutions and searching on the pieces: KaFFPaE, from graph partitioning (Sanders and Schulz 2012).
- Annealing with one place moved at a time: AZP (Openshaw 1977; Openshaw and Rao 1995).

## Formalizing it

Everything here is an experiment, not a proof. If you want to analyse the method, extend it or write it up, please do. The solver is in [core/](core), and [study/](study) rebuilds the test of `v0.1.0`. [docs/repository.md](docs/repository.md) says how the repository is arranged.

## Who made it

Dmitry Shkolnik directed the project, set its aims and chose the name. The code was written by Claude, Anthropic's AI model, under that direction.
