# Say where borders should run

A seam is a line on the map that region borders are drawn towards: the
edges of counties or of an earlier set of regions, or a map layer. Give
one, or a list of several, to the `seams` argument of
[`geoseam()`](https://dshkol.github.io/geoseam/reference/geoseam.md).

## Usage

``` r
seam(x, strength = 1, never_cross = FALSE, as = c("auto", "areas", "barrier"))
```

## Arguments

- x:

  Where the seam is. A column of the data (`county`, or in quotes
  `"county"`), a vector with a value for each place, or an sf or sfc
  layer of polygons or lines with a CRS, such as
  [`sf::st_read()`](https://r-spatial.github.io/sf/reference/st_read.html)
  gives. It is looked up in the data first, then where `seam()` is
  called.

- strength:

  How strongly borders follow the seam: 0 or more. See Details.

- never_cross:

  If `TRUE`, no region may lie on both sides of the seam.

- as:

  How to read a layer. `"auto"` takes polygons as areas and lines as
  barriers. `"barrier"` lets polygons, such as a wide river or lakes,
  separate the places on either side of them.

## Value

An object to pass to the `seams` argument of
[`geoseam()`](https://dshkol.github.io/geoseam/reference/geoseam.md) or
[`geoseam_vec()`](https://dshkol.github.io/geoseam/reference/geoseam_vec.md).

## Details

`strength` sets how strongly borders follow the seam. At 0 the seam
makes no difference. At 1, the default, the search does not hold borders
along it against a division, and keeps only the other borders simple.
(The border complexity in
[`glance()`](https://generics.r-lib.org/reference/glance.html) still
counts them all.) Above 1 they count in a division's favour: around 2
the seam is clearly preferred, and from about 4 it can outweigh the
data. Look then for thin strips along the seam whose places have little
in common. These steps are a rule of thumb from one map. If no region
may cross the seam, use `never_cross` and not a high strength. Where
several seams meet, the strongest one counts.

How much border complexity counts at all is set by `simplicity` in
[`geoseam()`](https://dshkol.github.io/geoseam/reference/geoseam.md). A
preferred seam needs it to be above 0, and is an error otherwise.
`never_cross` works without.

**Areas.** A column or a layer of polygons puts every place in one area,
and the border between two neighbours is on the seam when their areas
differ. A place goes to the polygon that covers the largest part of it,
however small, and places outside every polygon count as an area of
their own.

**Barriers.** For rivers and roads, think first about whether they must
divide the regions, and use `never_cross` if so. As a preference they
only move borders towards the line, and the regions usually explain a
little less. A layer of lines separates two neighbours when the straight
line between a point well inside one and a point well inside the other
(see
[`sf::st_point_on_surface()`](https://r-spatial.github.io/sf/reference/geos_unary.html))
crosses the layer at least once. The layer does not have to follow the
borders of the places exactly. Where a line runs through the middle of
places, each of them counts to the side its inner point is on. Many maps
draw a wide river as a long, thin polygon that covers the water. Like
any polygon it is then read as an area, and the places along both of its
banks can be put in it together. Give it with `as = "barrier"` to
separate the two banks instead. A line that ends halfway separates only
the places it passes between. In a dense street network nearly every
pair of places is separated, which says nothing; keep the main roads.

**Seams that are never crossed** can leave places cut off from the rest
of their side, for instance where others were left out for missing
values. Each such piece needs a region of its own, unless
`islands = "link"` in
[`geoseam()`](https://dshkol.github.io/geoseam/reference/geoseam.md)
joins it to the nearest place on the same side. For a barrier that is
the nearest place a straight link reaches without crossing it or leaving
the map; only real islands are linked over open water.

Layers are moved to the CRS of the data. For longitude and latitude,
lines are taken as straight between coordinates, whether or not
[`sf::sf_use_s2()`](https://r-spatial.github.io/sf/reference/s2.html) is
on, so the answer is the same either way. Layers that cross the
antimeridian are not handled.

## Examples

``` r
seam(county, strength = 2)
#> <geoseam seam> county, strength 2

library(sf)
nc <- st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE)
road <- st_sfc(st_linestring(rbind(c(-84, 35.4), c(-76, 35.9))), crs = st_crs(nc))

fit <- geoseam(nc, c(BIR74, SID74), k = 5, simplicity = 0.4,
  seams = seam(road), effort = 0.1, seed = 1)
#> ! 2 of the 5 regions are very small, against an average of 20: 3 (1 place), 5
#>   (1 place).
#> ℹ Give a `min_size` to prevent that. `min_size = 5` is a quarter of the
#>   average; `min_size = 0` allows small regions without this message.
glance(fit)
#> # A tibble: 1 × 6
#>       k variance_explained border_complexity sprawl along_seams seam_pairs      
#>   <int>              <dbl>             <dbl>  <dbl>       <dbl> <list>          
#> 1     5               66.6              17.7   97.6        17.1 <tibble [1 × 3]>
```
