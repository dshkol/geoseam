# What each option gives up

Makes the regions again without each of the options used in a fit, one
at a time, to show how much variance explained the option gives up and
how much it moves the regions. Every row is a new search of the same
length and seed.

## Usage

``` r
compare_options(fit)
```

## Arguments

- fit:

  A fit from
  [`geoseam()`](https://dshkol.github.io/geoseam/reference/geoseam.md).

## Value

A tibble. The first row is the fit itself, and each row after it is the
fit without one option:

- `without`, the option left out: `simplicity` (with the seams that
  depend on it), `compactness`, a seam, `min_size` or `max_size`.

- `k`, the number of regions.

- `variance_explained`, in percent, and `gain`, the points gained by
  leaving the option out.

- `border_complexity` and `sprawl`, in percent, as in
  [`geoseam()`](https://dshkol.github.io/geoseam/reference/geoseam.md).

- `moved`, the percent of places whose region is another one, after
  matching regions by the places they share.

A row holds `NA` if no regions were found without the option.

## Details

Differences between searches are partly chance. With a low `effort` that
chance can be larger than what an option gives up.

## Examples

``` r
library(sf)
#> Warning: package ‘sf’ was built under R version 4.5.2
#> Linking to GEOS 3.13.0, GDAL 3.8.5, PROJ 9.5.1; sf_use_s2() is TRUE
nc <- st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE)
fit <- geoseam(nc, c(BIR74, SID74), k = 5, simplicity = 0.4, min_size = 10,
  effort = 0.1, seed = 1)
compare_options(fit)
#> # A tibble: 3 × 7
#>   without        k variance_explained  gain border_complexity sprawl moved
#>   <chr>      <int>              <dbl> <dbl>             <dbl>  <dbl> <dbl>
#> 1 nothing        5               43.5  0                 24.7   20.1     0
#> 2 simplicity     5               46.1  2.57              39.4   24.6    13
#> 3 min_size       5               63.0 19.5               11.7   97.7    65
```
