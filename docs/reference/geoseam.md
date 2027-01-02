# Divide a map into connected regions of similar places

`geoseam()` groups the rows of an sf object, such as counties or census
tracts, into `k` connected regions that are as alike inside as possible
on the variables you choose. `fit$region` is the region of each row,
[`plot()`](https://r-spatial.github.io/sf/reference/plot.html) draws the
map, and [`summary()`](https://rdrr.io/r/base/summary.html) describes
the regions.
[`augment()`](https://generics.r-lib.org/reference/augment.html),
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
[`glance()`](https://generics.r-lib.org/reference/glance.html) return
the results as tables.

## Usage

``` r
geoseam(
  data,
  vars,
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

- data:

  An sf object with one row per place. Or a data frame or data.table
  with one geometry column, or with none if `nb` is given. Groups are
  ignored; see
  [`geoseam_vec()`](https://dshkol.github.io/geoseam/reference/geoseam_vec.md)
  for regions within groups.

- vars:

  \<[`tidy-select`](https://tidyselect.r-lib.org/reference/language.html)\>
  The variables to compare places on: `c(income, rent)`, or a character
  vector such as `c("income", "rent")`. They must be numeric. Geometry
  is never one of them.

- k:

  The number of regions, or `c(fewest, most)`.

- ...:

  Not used; the arguments that follow must be named.

- weight:

  \<[`data-masking`](https://rlang.r-lib.org/reference/args_data_masking.html)\>
  A column such as population, with or without quotes, in whose units
  `min_size` and `max_size` are given. Without it they count places. It
  has no part in the comparison of places.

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

  \<[`data-masking`](https://rlang.r-lib.org/reference/args_data_masking.html)\>
  The neighbours of each place, if not those worked out from the
  polygons: an spdep `nb` object, a list of row numbers, or a list
  column such as sfdep makes.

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

A `geoseam` object. `fit$region` is a factor with the region of each row
of the data, in the same order, `NA` for places left out. The object is
read with [`summary()`](https://rdrr.io/r/base/summary.html),
[`plot()`](https://r-spatial.github.io/sf/reference/plot.html),
[`st_as_sf()`](https://r-spatial.github.io/sf/reference/st_as_sf.html),
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html),
[`augment()`](https://generics.r-lib.org/reference/augment.html),
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
[`glance()`](https://generics.r-lib.org/reference/glance.html), see
[geoseam-methods](https://dshkol.github.io/geoseam/reference/geoseam-methods.md),
and goes into
[`compare_options()`](https://dshkol.github.io/geoseam/reference/compare_options.md)
and
[`stability()`](https://dshkol.github.io/geoseam/reference/stability.md).

## Details

Regions are judged on three things, each in percent:

- **Variance explained:** how alike the places in a region are. It is 0
  for a single region and 100 if all places within each region are the
  same.

- **Border complexity:** the share of all pairs of neighbours that a
  border between regions separates. A border that winds separates more
  pairs than a straight one.

- **Sprawl:** how far places lie from the middle of their region. It is
  the average squared distance, in percent of what it is with the whole
  map as one region.

The search looks for the division with the highest variance explained,
minus `simplicity` times border complexity, minus `compactness` times
sprawl. A [`seam()`](https://dshkol.github.io/geoseam/reference/seam.md)
changes how much the borders along it count. Complexity goes up and
sprawl goes down with the number of regions, so compare them only
between maps with the same number.

**Simple borders.** Asked only for places that are alike, the search
winds borders around single places to gain a sliver of similarity.
`simplicity` sets how strongly it avoids that. At the default of 0.4,
separating another one percent of all pairs of neighbours has to explain
at least 0.4 points more of the variation. At 0 border complexity does
not count, and higher values give simpler borders. The default of 0.4
worked well in development testing but is somewhat arbitrary and your
mileage may vary.

**Compact regions.** A region can have simple borders and still be long,
or wrap around others. `compactness` draws the places of a region
together. At 1, another percentage point of sprawl has to explain at
least one point more of the variation. It is 0 by default, because it
can cost a lot of similarity, and because a ring of like suburbs may
really be a ring. Every place counts the same, whatever its area, and
large regions count for more than small ones, so it also favours regions
of similar extent.

Try a few values and look at the maps;
[`compare_options()`](https://dshkol.github.io/geoseam/reference/compare_options.md)
shows how much variance explained each option gives up.

**Which division you get.** The search is random, and longer searches
find slightly better answers. It stops after a fixed amount of work, so
the same seed and `effort` give the same regions on the same
installation, however busy the computer is. With `seconds` it stops by
the clock instead, and answers can vary. With `effort = 1` and two cores
a whole call takes 0.5 seconds for 100 places, 2.2 for 500, 3.1 for
1,000 and 6.9 for 3,000: medians measured with the bench package on an
Apple M4 Pro, by [this
script](https://github.com/dshkol/geoseam/tree/main/study/speed). Lower
`effort` while exploring.

**A caution.** Data without any regions in it are divided just as
readily. A high share of variance explained does not show that the
regions are real.

Neighbours are places whose polygons share an edge (rook contiguity).
With `queen = TRUE`, touching at a point is enough (queen contiguity).
For longitude and latitude this is judged on the coordinates as they
stand, so the answer does not depend on
[`sf::sf_use_s2()`](https://r-spatial.github.io/sf/reference/s2.html),
and places are not joined across the antimeridian. Give `nb` for
anything else.

## See also

[`seam()`](https://dshkol.github.io/geoseam/reference/seam.md) for
borders along counties and other existing lines.

## Examples

``` r
library(sf)
nc <- st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE)
nc$sids <- 1000 * nc$SID74 / nc$BIR74
nc$nonwhite <- nc$NWBIR74 / nc$BIR74

fit <- geoseam(nc, c("sids", "nonwhite"), k = 6, simplicity = 0.3, effort = 0.1, seed = 1)
#> ! 1 of the 6 regions is very small, against an average of 16.7: 5 (1 place).
#> ℹ Give a `min_size` to prevent that. `min_size = 5` is a quarter of the
#>   average; `min_size = 0` allows small regions without this message.
fit
#> <geoseam> 6 regions from 100 places
#> Variables: sids, nonwhite
#> Variance explained: 69.3%
#> Border complexity: 15.2%
#> Sprawl: 23.6% of the whole map's
#> Search: effort 0.1, seed 1
plot(fit)

nc$region <- fit$region

# the same in a pipe
nc |>
  geoseam(c(sids, nonwhite), k = 6, simplicity = 0.3, effort = 0.1, seed = 1) |>
  tidy()
#> ! 1 of the 6 regions is very small, against an average of 16.7: 5 (1 place).
#> ℹ Give a `min_size` to prevent that. `min_size = 5` is a quarter of the
#>   average; `min_size = 0` allows small regions without this message.
#> Simple feature collection with 6 features and 6 fields
#> Geometry type: GEOMETRY
#> Dimension:     XY
#> Bounding box:  xmin: -84.32385 ymin: 33.88199 xmax: -75.45698 ymax: 36.58965
#> Geodetic CRS:  NAD27
#> # A tibble: 6 × 7
#>   .region .places .size .variation  sids nonwhite                       geometry
#>   <fct>     <int> <dbl>      <dbl> <dbl>    <dbl>                 <GEOMETRY [°]>
#> 1 1            41    41      15.0  1.34     0.122 POLYGON ((-80.05907 35.17708,…
#> 2 2             9     9       3.69 0.800    0.393 MULTIPOLYGON (((-76.00288 35.…
#> 3 3             6     6       1.01 4.98     0.676 POLYGON ((-76.7075 36.26613, …
#> 4 4            38    38       9.96 2.16     0.400 MULTIPOLYGON (((-76.46926 34.…
#> 5 5             1     1       0    9.55     0.606 POLYGON ((-79.90142 34.85241,…
#> 6 6             5     5       1.04 4.23     0.566 POLYGON ((-79.45597 34.63409,…

# between 4 and 8 regions with at least 20,000 births each
nc |>
  geoseam(c(sids, nonwhite), k = c(4, 8), weight = BIR74, min_size = 20000,
    effort = 0.1, seed = 1) |>
  glance()
#> # A tibble: 1 × 6
#>       k variance_explained border_complexity sprawl along_seams seam_pairs      
#>   <int>              <dbl>             <dbl>  <dbl>       <dbl> <list>          
#> 1     8               66.8              32.0   12.5          NA <tibble [0 × 3]>
```
