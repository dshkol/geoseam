# Changelog

## geoseam (development version)

- The option `corners` is now called `queen`, as in spdep and sfdep:
  `queen = TRUE` also counts places that touch only at a point as
  neighbours. The default is still rook contiguity, a shared edge.
- The messages for a seam in the wrong form say how to put it right: a
  file name, a single shape, a missing CRS, or an object from sp or
  terra. A seam column with a different value for every place, such as
  an identifier, gives a warning.
- [`stability()`](https://dshkol.github.io/geoseam/reference/stability.md)
  is two to three times as fast on larger maps.

## geoseam 0.2.0

First public release. Version 0.1.0 was the solver alone, as it was
first tested on real maps.

- [`geoseam()`](https://dshkol.github.io/geoseam/reference/geoseam.md)
  divides an sf object or a data frame into connected regions of similar
  places, with a fixed number of regions or a range, and limits on size.
  Columns are named with or without quotes. The regions are in
  `fit$region`;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`st_as_sf()`](https://r-spatial.github.io/sf/reference/st_as_sf.html)
  and [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)
  work on the result, and so do
  [`augment()`](https://generics.r-lib.org/reference/augment.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`glance()`](https://generics.r-lib.org/reference/glance.html).
- [`geoseam_vec()`](https://dshkol.github.io/geoseam/reference/geoseam_vec.md)
  returns the regions as a factor, for
  [`mutate()`](https://dplyr.tidyverse.org/reference/mutate.html), for
  `:=` in a data.table or for `$<-`, also within groups.
- `simplicity` keeps borders simple. The default of 0.4 is a starting
  point for readable maps, not a derived or best value; 0 looks only at
  how alike places are. `compactness` keeps regions compact, and is 0
  unless you ask for it.
- [`seam()`](https://dshkol.github.io/geoseam/reference/seam.md) draws
  borders towards existing lines: columns such as a county, polygons,
  and lines such as rivers. `never_cross = TRUE` forbids crossing them.
- [`compare_options()`](https://dshkol.github.io/geoseam/reference/compare_options.md)
  shows how much variance explained each option gives up.
- [`stability()`](https://dshkol.github.io/geoseam/reference/stability.md)
  shows how settled each border and each place is, by drawing the
  regions again many times with noise added to the data.
- The search uses two processor cores by default. The same seed gives
  the same regions, whatever the number of cores.
- Two datasets, `philadelphia` and `schuylkill`: the 998 census tracts
  around Philadelphia with estimates and margins of error, and the river
  that runs through them.
- Six vignettes: a start, shape and size, seams, stability, difficult
  data, and the method with its results on 18 real maps.
