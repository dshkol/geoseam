# geoseam

geoseam divides a map into connected regions whose places are as alike
as possible. It takes sf objects, and works in base R, in tidyverse
pipelines and with data.table. You choose the variables and the number
of regions, and can set limits on population, ask for simpler shapes, or
have borders follow counties and rivers. It then shows which of the
borders are firm.

It is the R package of [geoSEAM](https://github.com/dshkol/geoseam).
There is one for Python too, with the same solver and the same answers.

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

Ten regions of the census tracts around Philadelphia, alike in income,
education and renting, with at least 200,000 people in each:

``` r
library(sf)
library(dplyr)
library(ggplot2)
library(geoseam)

fit <- philadelphia |>
  mutate(log_income = log(income)) |>
  geoseam(c(log_income, degree, renters),
    k = 10, weight = population, min_size = 200000,
    na = "omit", islands = "link", seed = 1
  )

fit
#> <geoseam> 10 regions from 984 places
#> Variables: log_income, degree, renters
#> Variance explained: 65.1%
#> Border complexity: 18.5%
#> Sprawl: 53.8%
#> Region sizes: 200,298 to 1,083,896
#> Left out for missing values: 14 places
#> Search: effort 1, seed 1

ggplot(philadelphia) +
  geom_sf(aes(fill = income), colour = NA) +
  geom_sf(data = tidy(fit), fill = NA, colour = "black", linewidth = 0.5) +
  scale_fill_viridis_c(option = "mako", direction = -1, na.value = "grey85", name = "income, $") +
  theme_void()
```

![Household income by census tract around Philadelphia, with the borders
of ten regions drawn over it.](reference/figures/README-example-1.png)

Without the tidyverse:

``` r
fit <- geoseam(tracts, c("income", "rent"), k = 8, weight = "population")

tracts$region <- fit$region
plot(fit)
summary(fit)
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
  simpler shapes, limits on population, and the number of regions
- [`vignette("seams")`](https://dshkol.github.io/geoseam/articles/seams.md):
  borders along counties, rivers and earlier regions
- [`vignette("stability")`](https://dshkol.github.io/geoseam/articles/stability.md):
  how settled the borders are
- [`vignette("your-data")`](https://dshkol.github.io/geoseam/articles/your-data.md):
  missing values, islands and your own neighbours
- [`vignette("method")`](https://dshkol.github.io/geoseam/articles/method.md):
  how the search works, how it compares, and when to use something else
