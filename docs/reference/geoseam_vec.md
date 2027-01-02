# Regions as a column

The same as
[`geoseam()`](https://dshkol.github.io/geoseam/reference/geoseam.md),
but it takes columns and returns the regions as a factor, for
[`dplyr::mutate()`](https://dplyr.tidyverse.org/reference/mutate.html),
for `:=` in a data.table, or for `$<-`. By group it makes regions within
each group.

## Usage

``` r
geoseam_vec(
  x,
  geometry = NULL,
  k,
  ...,
  weight = NULL,
  min_size = NULL,
  max_size = NULL,
  simplicity = 0.4,
  compactness = 0,
  border = c("count", "length"),
  seams = NULL,
  nb = NULL,
  queen = FALSE,
  islands = c("error", "link"),
  na = c("error", "omit"),
  standardize = TRUE,
  effort = 1,
  seconds = NULL,
  seed = NULL,
  cores = getOption("geoseam.cores", 2)
)
```

## Arguments

- x:

  The variables: a data frame, such as
  [`dplyr::pick()`](https://dplyr.tidyverse.org/reference/pick.html)
  returns, a matrix or one numeric vector. Geometry columns are left
  out.

- geometry:

  The geometry column. Not needed if `nb` is given.

- k:

  The number of regions, or `c(fewest, most)`.

- ...:

  Not used; the arguments that follow must be named.

- weight:

  A number for each place, such as its population.

- min_size, max_size:

  The least and most a region may hold: places, or with a `weight` the
  units of that column, such as people. Without a `min_size` a message
  names regions below a tenth of the average size, and without a
  `weight` also single places if the average is four or more. Any
  `min_size`, also 0, turns it off.

- simplicity:

  How strongly to keep borders simple: 0 or more. One more percentage
  point of border complexity has to explain at least this many more
  points of the variation. The default of 0.4 is a starting point. See
  Details.

- compactness:

  How strongly to keep regions compact: 0, the default, or more. One
  more percentage point of sprawl has to explain at least this many more
  points of the variation. Needs the geometry of the places. See
  Details.

- border:

  What border complexity counts: `"count"` every pair of neighbours
  alike, `"length"` in proportion to the border they share.

- seams:

  Where borders should preferably run: a
  [`seam()`](https://dshkol.github.io/geoseam/reference/seam.md) or a
  list of them. Does not work with `simplicity = 0`, unless the seam is
  never crossed.

- nb:

  The neighbours of each place, if not those worked out from the
  polygons.

- queen:

  Which places are neighbours: by default those that share an edge (rook
  contiguity), and with `TRUE` also those that touch only at a point
  (queen contiguity). A region can then hang together at a single point.

- islands:

  What to do when the map is in separate pieces: stop and name the rows,
  or `"link"` each piece to the nearest place. With a seam that is never
  crossed, a piece is linked to the nearest place on its own side, also
  when it is cut off only there. A message names the rows.

- na:

  What to do about missing values: stop, or `"omit"` those places and
  give them the region `NA`.

- standardize:

  Give every variable the same spread first?

- effort:

  How much work to put into the search. See Details.

- seconds:

  Search for this long instead.

- seed:

  A whole number that decides the random choices. By default it is drawn
  from R's generator, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) works.

- cores:

  The number of processor cores to use. With `effort` it changes how
  long the search takes and not the regions.
  `options(geoseam.cores = 4)` sets it for the whole session.

## Value

A factor with a region for each place, with levels `"1"` to `k` in order
of first appearance.

## Details

Each group is a search of its own, so the time depends on the size of
the groups: with `effort = 1` and two cores, under a second for one of
100 places and about 2 for one of 350. Lower `effort` when there are
many.

`weight`, `nb` and the columns named in
[`seam()`](https://dshkol.github.io/geoseam/reference/seam.md) are found
in the data as anywhere in
[`mutate()`](https://dplyr.tidyverse.org/reference/mutate.html). In
grouped data `nb` would have to count rows within the group.

## Examples

``` r
library(sf)
nc <- st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE)
nc$region <- geoseam_vec(nc[c("BIR74", "SID74")], nc$geometry, k = 5, effort = 0.1)
#> ! 2 of the 5 regions are very small, against an average of 20: 3 (1 place), 5
#>   (1 place).
#> ℹ Give a `min_size` to prevent that. `min_size = 5` is a quarter of the
#>   average; `min_size = 0` allows small regions without this message.

library(dplyr, warn.conflicts = FALSE)
nc |>
  mutate(region = geoseam_vec(pick(BIR74, SID74), geometry, k = 5, effort = 0.1)) |>
  group_by(region) |>
  summarise(births = sum(BIR74))
#> ! 2 of the 5 regions are very small, against an average of 20: 3 (1 place), 5
#>   (1 place).
#> ℹ Give a `min_size` to prevent that. `min_size = 5` is a quarter of the
#>   average; `min_size = 0` allows small regions without this message.
#> Simple feature collection with 5 features and 2 fields
#> Geometry type: GEOMETRY
#> Dimension:     XY
#> Bounding box:  xmin: -84.32385 ymin: 33.88199 xmax: -75.45698 ymax: 36.58965
#> Geodetic CRS:  NAD27
#> # A tibble: 5 × 3
#>   region births                                                         geometry
#>   <fct>   <dbl>                                                   <GEOMETRY [°]>
#> 1 1      240919 MULTIPOLYGON (((-76.00288 35.06944, -75.90395 35.13249, -75.811…
#> 2 2       28042 POLYGON ((-79.53058 36.23616, -80.02567 36.25023, -80.45301 36.…
#> 3 3       21588 POLYGON ((-81.04904 35.13201, -81.02844 35.10541, -81.06555 35.…
#> 4 4       28255 POLYGON ((-78.84566 34.50745, -78.8526 34.56658, -78.80332 34.6…
#> 5 5       11158 POLYGON ((-77.1566 34.66064, -77.12939 34.68491, -77.14896 34.7…
```
