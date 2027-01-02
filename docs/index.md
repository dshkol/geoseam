# geoseam

Spatially constrained clustering with flexible control over region size,
shape and boundaries.

Implements [geoSEAM](https://github.com/dshkol/geoseam), a
regionalization algorithm that partitions geographic units into
spatially contiguous regions while minimizing within-region variation
across selected attributes. Supports a fixed or variable number of
regions, constraints on region size and population, and configurable
preferences for compactness, boundary simplicity and alignment with
existing geographic boundaries. Provides tools for assessing the
stability of regions and their boundaries under perturbations of the
input data.

Designed for native integration with sf and tidyverse workflows. The
algorithm uses simulated annealing with exchange, split and merge
operations, drawing on the recombination approach of DeFord, Duchin and
Solomon (2021),
[doi:10.1162/99608f92.eb30390f](https://doi.org/10.1162/99608f92.eb30390f),
and combines solutions from multiple searches. The solver and the
options are the same as in the Python package.

## Installation

The package is not on CRAN yet. It needs a C++ compiler, which on
Windows comes with
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) and on macOS
with the Xcode command line tools.

``` r
# install.packages("remotes")
remotes::install_github("dshkol/geoseam", subdir = "r")
```

## Example

Eight regions of the census tracts around Philadelphia, alike in income,
education and renting, with at least 200,000 people in each, and borders
along county lines where that explains nearly as much:

``` r
library(sf)
library(ggplot2)
library(geoseam)

fit <- philadelphia |>
  geoseam(c(income, degree, renters),
    k = 8, weight = population, min_size = 200000, seams = seam(county),
    na = "omit", islands = "link", seed = 1
  )

fit
#> <geoseam> 8 regions from 984 places
#> Variables: income, degree, renters
#> Variance explained: 62.5%
#> Border complexity: 19.3%, with 15.4% of the borders along seams
#> Sprawl: 58.9% of the whole map's
#> Seam county: strength 1, between 174 of 2,660 pairs of neighbours, 45.4% of them separated
#> Region sizes: 200,277 to 1,194,079 in weight
#> Left out for missing values: 14 places
#> Search: effort 1, seed 1

ggplot(philadelphia) +
  geom_sf(aes(fill = income), colour = NA) +
  geom_sf(data = tidy(fit), fill = NA, colour = "black", linewidth = 0.5) +
  scale_fill_viridis_c(option = "mako", direction = -1, na.value = "grey85", name = "income, $") +
  theme_void()
```

![Household income by census tract around Philadelphia, with the borders
of eight regions drawn over it.](reference/figures/README-example-1.png)

Without the tidyverse:

``` r
library(geoseam)

fit <- geoseam(philadelphia, c("income", "degree"), k = 8, na = "omit", islands = "link")
plot(fit)
summary(fit)

tracts <- philadelphia
tracts$region <- fit$region          # a data frame

tracts <- data.table::as.data.table(philadelphia)
tracts[, region := fit$region]       # a data.table
```

- `fit$region` has the region of each row, and `st_as_sf(fit)` is the
  whole map with a column `.region`.
- `augment(fit)`, `tidy(fit)` and `glance(fit)` work as in broom: a row
  for each place, for each region, and for the whole fit.
- `compare_options(fit)` shows how much variance explained each option
  gives up.
- `stability(fit)` draws the regions again with noise in the data, and
  shows which borders come back.

## Learn more

- [`vignette("geoseam")`](https://dshkol.github.io/geoseam/articles/geoseam.md):
  get started
- [`vignette("shape-and-size")`](https://dshkol.github.io/geoseam/articles/shape-and-size.md):
  simple borders, compact regions, limits on population, and the number
  of regions
- [`vignette("seams")`](https://dshkol.github.io/geoseam/articles/seams.md):
  borders along counties, rivers and earlier regions
- [`vignette("stability")`](https://dshkol.github.io/geoseam/articles/stability.md):
  how settled the borders are
- [`vignette("your-data")`](https://dshkol.github.io/geoseam/articles/your-data.md):
  missing values, islands and your own neighbours
- [`vignette("method")`](https://dshkol.github.io/geoseam/articles/method.md):
  how the search works, how it compares, and when to use something else
