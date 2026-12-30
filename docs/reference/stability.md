# How settled each border and each place is

Draws the regions again many times, each time with a little noise added
to the data, and counts how often every border comes back and every
place stays in its region. The regions of the fit and your data stay as
they are.

## Usage

``` r
stability(
  fit,
  noise = 0.25,
  times = 50,
  ...,
  effort = NULL,
  seed = NULL,
  cores = NULL,
  progress = TRUE
)

# S3 method for class 'geoseam_stability'
augment(x, ...)

# S3 method for class 'geoseam_stability'
st_as_sf(x, ...)

# S3 method for class 'geoseam_stability'
as.data.frame(x, row.names = NULL, optional = FALSE, ...)

# S3 method for class 'geoseam_stability'
tidy(x, ...)

# S3 method for class 'geoseam_stability'
glance(x, ...)

# S3 method for class 'geoseam_stability'
print(x, ...)

# S3 method for class 'geoseam_stability'
plot(x, type = c("places", "borders"), ...)
```

## Arguments

- fit:

  A fit from
  [`geoseam()`](https://dshkol.github.io/geoseam/reference/geoseam.md).

- noise:

  How much noise to add. One number is a share of the spread of each
  variable: 0.25 adds noise with a quarter of its standard deviation. Or
  a data frame with the standard error of every value: one row for each
  row of the data, and a column for each variable, with the variable's
  name. A margin of error from the American Community Survey is 1.645
  standard errors.

- times:

  How many redraws.

- ...:

  Not used; the arguments that follow must be named.

- effort, cores:

  As in
  [`geoseam()`](https://dshkol.github.io/geoseam/reference/geoseam.md).
  By default those of the fit. A lower `effort` is quicker, and then
  some changes come from the search and not from the noise; `noise = 0`
  shows how many.

- seed:

  A whole number that decides the noise and the searches. By default it
  is drawn from R's generator, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) works.

- progress:

  Show a progress bar? It appears after a few seconds.

- x:

  A result of `stability()`.

- row.names, optional:

  Not used.

- type:

  What to draw: `"places"`, coloured by how often they stay in their
  region, with the borders of the fit; or `"borders"`, darker and wider
  the more often they come back, also those that are not in the fit.

## Value

A `geoseam_stability` object, for:

- [`augment()`](https://generics.r-lib.org/reference/augment.html): the
  data with `.region`; `.stays`, the percent of redraws in which the
  place is in that region; `.runner_up`, the region it is in most often
  otherwise; and `.runner_up_share`, the percent of redraws in which it
  is there.
  [`st_as_sf()`](https://r-spatial.github.io/sf/reference/st_as_sf.html)
  and [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)
  return the same as an sf object and a data frame.

- [`tidy()`](https://generics.r-lib.org/reference/tidy.html): a row for
  each pair of neighbours with a border between them in the fit or in
  any redraw. `.from` and `.to` are row numbers, `.redraws` is the
  percent of redraws with a border there, and `.drawn` says if the fit
  has it. If the data has a geometry it has the line the two places
  share, empty if there is none.

- [`glance()`](https://generics.r-lib.org/reference/glance.html): one
  row with `times`; `stays`, the average of `.stays`; `under_half`, the
  number of places in their region in less than half of the redraws; and
  `borders_return`, the average of `.redraws` over the borders of the
  fit.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html): a map of the
  places, or with `type = "borders"` of the borders.

## Details

All options of the fit are used again. The number of regions is kept at
the one the fit has, also if `k` was a range. The regions of each redraw
are matched to those of the fit by the places they share, the largest
overlaps first.

## This takes a while

Every redraw is a full search, so 50 redraws take about 50 times as long
as the fit did: under a minute for 200 places, several minutes for
3,000. A message says how long to expect when it is more than half a
minute, and a progress bar shows the time left. To make it shorter,
lower `times` or `effort`, or give more `cores`. It can be interrupted
at any time, but then nothing is returned.

## What the shares mean

A share is the percent of redraws at the noise you chose, and not the
chance that a border is right. More noise makes everything look less
settled, so `noise` matters more than any other option here. The default
is a judgement; if your data come with standard errors, give those
instead.

With 50 redraws a share near 50 percent is uncertain by about 14 points
either way, and with 200 by about 7.

## See also

[`compare_options()`](https://dshkol.github.io/geoseam/reference/compare_options.md)
for what each option changes.

## Examples

``` r
library(sf)
nc <- st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE)
fit <- geoseam(nc, c(BIR74, SID74), k = 4, min_size = 5, effort = 0.1, seed = 1)

settled <- stability(fit, times = 10, seed = 1)
#> Drawing the regions again ■■■■■■■■■■■■■■■■                  50% | ETA:  1s
#> Drawing the regions again ■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■■  100% | ETA:  0s
settled
#> <geoseam stability> 4 regions drawn again 10 times
#> Noise: 0.25 of the spread of each variable
#> Places stay in their region: 82.7% of redraws on average
#> In it less than half of the time: 7 of 100 places
#> Borders come back: 72.5% of redraws on average
#> Seed: 1
plot(settled)

plot(settled, type = "borders")


# the counties that could as well be elsewhere
places <- st_as_sf(settled)
places[places$.stays < 75, c("NAME", ".region", ".stays", ".runner_up")]
#> Simple feature collection with 33 features and 4 fields
#> Geometry type: MULTIPOLYGON
#> Dimension:     XY
#> Bounding box:  xmin: -82.88111 ymin: 33.88199 xmax: -76.2877 ymax: 36.54789
#> Geodetic CRS:  NAD27
#> First 10 features:
#>          NAME .region .stays .runner_up                       geometry
#> 12 Rockingham       1     50          3 MULTIPOLYGON (((-79.53051 3...
#> 16    Halifax       2     70          1 MULTIPOLYGON (((-77.33221 3...
#> 25    Forsyth       3     70          4 MULTIPOLYGON (((-80.0381 36...
#> 26   Guilford       3     70          4 MULTIPOLYGON (((-79.53782 3...
#> 27   Alamance       1     10          3 MULTIPOLYGON (((-79.24619 3...
#> 29     Orange       1     60          4 MULTIPOLYGON (((-79.01814 3...
#> 31       Nash       2     60          1 MULTIPOLYGON (((-78.18693 3...
#> 33  Edgecombe       2     70          1 MULTIPOLYGON (((-77.67122 3...
#> 42   Davidson       3     50          1 MULTIPOLYGON (((-80.06441 3...
#> 49     Wilson       2     60          1 MULTIPOLYGON (((-78.06533 3...
```
