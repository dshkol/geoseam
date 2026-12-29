# geoSEAM

Divides places on a map into connected regions that are as alike inside as possible. You choose the number of regions, and can set limits on the total weight of each, such as a minimum population.

The name is the search: **s**plit, **e**xchange, **a**nneal, **m**erge.

There is one solver, in C++, and two packages called `geoseam` that hold it: one for [R](r) and one for [Python](python). Both need a C++ compiler to install, and give the same regions for the same data, options and seed on the same machine. The R package is checked on macOS, Linux and Windows. The Python package is checked on macOS; its checks on Linux and Windows are set up and have not run yet.

```sh
git clone https://github.com/dshkol/geoseam
cd geoseam
```

## R

For `sf` objects in tidyverse pipelines. Needs only sf and packages that come with the tidyverse:

```r
# install.packages("remotes")
remotes::install_local("r")
```

```r
library(sf); library(dplyr); library(geoseam)

fit <- tracts |>
  geoseam(c(income, rent), k = 8,
          seams = list(seam(county, strength = 2), seam(rivers)))

augment(fit)    # the tracts, with a column .region
tidy(fit)       # one row per region
glance(fit)     # one row for the fit, with how much of each seam is used
```

The [vignette](r/vignettes/geoseam.Rmd) has more.

## Python

For GeoPandas. Needs Python 3.12, GeoPandas 1.0 and what comes with it, or later:

```sh
pip install ./python
```

```python
import geoseam
from geoseam import seam

fit = geoseam.geoseam(tracts, ["income", "rent"], k=8, seams=[seam("county", strength=2), seam(rivers)])

tracts["region"] = fit.labels    # a Series on the index of tracts
fit.regions                      # one row per region
fit.summary                      # one row for the fit
fit.seams                        # how much of each seam is used
```

`geoseam.regions(X, nb, k=12)` does the same for arrays without a map. More in [python/](python/README.md).

## Seams and the price of borders

`seam()` draws the borders of the regions towards existing lines: a column such as a county, a layer of polygons, or lines such as rivers and roads.

Asked only for places that are alike, the search winds borders around single places to gain a sliver of similarity. So each border has a price, `compactness`. At the default of 0.4, another 1% of neighbouring pairs is split only if that explains at least 0.4 points more of the variation. With 0 only similarity counts, and higher values give simpler shapes. The default is a judgement, a starting point that gave readable maps in our trials, not a derived or best value. Try a few and look at the maps; `compare_options(fit)` in R and `fit.compare_options()` in Python show what the price costs.

## How long it searches

The search stops after a fixed amount of work, so the same seed gives the same answer. `effort = 1` takes about 1 to 2 seconds for 100 places on a recent laptop, 8 for 500 and 10 for 1,000, and 5 more for every further 1,000. With `seconds` it stops by the clock instead, and the same seed can give a slightly different answer each time.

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
