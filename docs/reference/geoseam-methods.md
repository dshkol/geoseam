# Get results out of a fit

- `fit$region` is a factor with the region of each row of the data.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  map, and [`summary()`](https://rdrr.io/r/base/summary.html) prints the
  fit and its regions; `summary(fit)$regions` is the table of regions,
  without outlines.

- [`st_as_sf()`](https://r-spatial.github.io/sf/reference/st_as_sf.html)
  returns the data as an sf object, and
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) as a
  data frame, with the region of each place in a new column, `.region`.

The same for those who know the broom package:

- [`augment()`](https://generics.r-lib.org/reference/augment.html)
  returns the data as it was given, and `.region`.

- [`tidy()`](https://generics.r-lib.org/reference/tidy.html) returns one
  row per region.

- [`glance()`](https://generics.r-lib.org/reference/glance.html) returns
  one row for the whole fit.

## Usage

``` r
# S3 method for class 'geoseam'
augment(x, ...)

# S3 method for class 'geoseam'
st_as_sf(x, ...)

# S3 method for class 'geoseam'
as.data.frame(x, row.names = NULL, optional = FALSE, ...)

# S3 method for class 'geoseam'
tidy(x, ...)

# S3 method for class 'geoseam'
glance(x, ...)

# S3 method for class 'geoseam'
print(x, ...)

# S3 method for class 'geoseam'
summary(object, ...)

# S3 method for class 'geoseam'
plot(x, ...)
```

## Arguments

- x, object:

  A fit from
  [`geoseam()`](https://dshkol.github.io/geoseam/reference/geoseam.md).

- ...:

  Not used. For
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), passed on to
  the sf method.

- row.names, optional:

  Not used.

## Value

[`augment()`](https://generics.r-lib.org/reference/augment.html): the
data with its class, groups, row order and columns unchanged, and
`.region`, a factor, at the end.

[`tidy()`](https://generics.r-lib.org/reference/tidy.html): a tibble, or
an sf object if the data has a geometry, with a row for each region and
columns

- `.region`, the region.

- `.places`, how many places it has.

- `.size`, the sum of `weight` in it, or the number of places again.

- `.variation`, the variation left inside it, in percent of all
  variation. Together with the variance explained these add up to 100.

- the mean of each variable, in its own units.

- the outline of the region.

[`glance()`](https://generics.r-lib.org/reference/glance.html): a tibble
with one row and columns

- `k`, the number of regions.

- `variance_explained`, in percent.

- `border_complexity`, the percent of all pairs of neighbours that a
  border between regions separates, by count or by length as chosen in
  `border`.

- `sprawl`, how far places lie from the middle of their region, in
  percent of what it is with the whole map as one region. `NA` without a
  geometry.

- `along_seams`, the percent of the borders between regions that lie on
  a seam.

- `seam_pairs`, a list column with a tibble that has a row for each
  `seam`: how many `pairs` of neighbours it separates, and how many of
  those are `used` as borders between regions.
  `tidyr::unnest(glance(fit), seam_pairs)` gives them as columns.

## Examples

``` r
library(sf)
nc <- st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE)
fit <- geoseam(nc, c(BIR74, SID74), k = 4, effort = 0.1, seed = 1)
#> ! 3 of the 4 regions are very small, against an average of 25: 3 (1 place), 2
#>   (2 places), 4 (2 places).
#> ℹ Give a `min_size` to prevent that. `min_size = 7` is a quarter of the
#>   average; `min_size = 0` allows small regions without this message.
plot(fit)

table(fit$region)
#> 
#>  1  2  3  4 
#> 95  2  1  2 
summary(fit)
#> <geoseam> 4 regions from 100 places
#> Variables: BIR74, SID74
#> Variance explained: 55.9%
#> Border complexity: 10.0%
#> Sprawl: 98.9% of the whole map's
#> Search: effort 0.1, seed 1
#> 
#> # A tibble: 4 × 6
#>   .region .places .size .variation  BIR74 SID74
#> * <fct>     <int> <dbl>      <dbl>  <dbl> <dbl>
#> 1 1            95    95      40.2   2653.  5.48
#> 2 2             2     2       1.02 14021  16.5 
#> 3 3             1     1       0    21588  44   
#> 4 4             2     2       2.86 14128. 34.5 

map <- st_as_sf(fit)
map[1:3, c("NAME", ".region")]
#> Simple feature collection with 3 features and 2 fields
#> Geometry type: MULTIPOLYGON
#> Dimension:     XY
#> Bounding box:  xmin: -81.74107 ymin: 36.23388 xmax: -80.43531 ymax: 36.58965
#> Geodetic CRS:  NAD27
#>        NAME .region                       geometry
#> 1      Ashe       1 MULTIPOLYGON (((-81.47276 3...
#> 2 Alleghany       1 MULTIPOLYGON (((-81.23989 3...
#> 3     Surry       1 MULTIPOLYGON (((-80.45634 3...

tidy(fit)
#> Simple feature collection with 4 features and 6 fields
#> Geometry type: GEOMETRY
#> Dimension:     XY
#> Bounding box:  xmin: -84.32385 ymin: 33.88199 xmax: -75.45698 ymax: 36.58965
#> Geodetic CRS:  NAD27
#> # A tibble: 4 × 7
#>   .region .places .size .variation  BIR74 SID74                         geometry
#>   <fct>     <int> <dbl>      <dbl>  <dbl> <dbl>                   <GEOMETRY [°]>
#> 1 1            95    95      40.2   2653.  5.48 MULTIPOLYGON (((-76.46926 34.69…
#> 2 2             2     2       1.02 14021  16.5  POLYGON ((-79.53058 36.23616, -…
#> 3 3             1     1       0    21588  44    POLYGON ((-81.04904 35.13201, -…
#> 4 4             2     2       2.86 14128. 34.5  POLYGON ((-78.84566 34.50745, -…
glance(fit)
#> # A tibble: 1 × 6
#>       k variance_explained border_complexity sprawl along_seams seam_pairs      
#>   <int>              <dbl>             <dbl>  <dbl>       <dbl> <list>          
#> 1     4               55.9              9.96   98.9          NA <tibble [0 × 3]>
```
