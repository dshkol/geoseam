# Missing values, islands and your own neighbours

Real maps have gaps, islands and odd shapes. geoseam stops and names the
rows instead of deciding quietly what to do about them. This vignette
shows the messages you may meet and the choices they offer.

``` r
library(sf)
library(dplyr)
library(ggplot2)
library(geoseam)

theme_set(theme_void())
```

## Missing values

``` r
tracts <- philadelphia |>
  mutate(log_income = log(income))

tracts |>
  geoseam(c(log_income, renters), k = 8)
#> Error in `geoseam()`:
#> ! Values are missing in log_income and renters, in 14 rows.
#> ✖ Look at rows 143, 248, 403, 559, 669, 989 and 8 more.
#> ℹ Fill them, or use `na = "omit"` to leave those places out.
```

`na = "omit"` leaves those tracts out of the search. They stay in the
result, with `NA` as their region.

``` r
fit <- tracts |>
  geoseam(c(log_income, renters), k = 8, na = "omit", islands = "link", effort = 0.2, seed = 1)

augment(fit) |>
  st_drop_geometry() |>
  count(.region)
#> # A tibble: 9 × 2
#>   .region     n
#>   <fct>   <int>
#> 1 1         194
#> 2 2         429
#> 3 3          77
#> 4 4           5
#> 5 5          93
#> 6 6          69
#> 7 7          35
#> 8 8          82
#> 9 NA         14
```

Filling the gaps, for instance with the average of the neighbours, is a
decision about your data that geoseam leaves to you.

## Scales and skew

Variables get the same spread before places are compared, so dollars and
percentages count alike. Two things are left to you:

- **Skewed variables.** A few very rich tracts can take up regions of
  their own. A logarithm, as above, often helps.
- **Variables that say the same thing.** Income, home value and
  education are closely related. Using all three gives that one theme
  three votes.

If your variables are on a common scale already, such as shares of the
same total, keep it with `standardize = FALSE`.

## Islands

Regions have to be connected, so a map in several pieces needs a
decision. The error names the pieces:

``` r
two <- philadelphia |>
  filter(county %in% c("Bucks", "Chester"), !is.na(degree))

two |>
  geoseam(degree, k = 4)
#> Error in `geoseam()`:
#> ! The map is in 2 separate pieces.
#> ✖ Apart from the largest piece: rows 143, 144, 145, 146, 147, 148 and 110 more.
#> ℹ Use `islands = "link"` to join each piece to its nearest one, or give the
#>   links in `nb`.
```

`islands = "link"` joins each piece to the nearest place, and says what
it joined:

``` r
two |>
  geoseam(degree, k = 4, islands = "link", effort = 0.2, seed = 1)
#> ℹ Joined separate pieces of the map to the nearest place, by
#> row: 68 to 164.
#> <geoseam> 4 regions from 258 places
#> Variables: degree
#> Variance explained: 72.7%
#> Border complexity: 12.6%
#> Sprawl: 33.2% of the whole map's
#> Search: effort 0.2, seed 1
```

A region can then reach across the gap. If it should not, make the
regions of each piece by itself, as in the last section.

## Who is a neighbour

Places are neighbours when their outlines share an edge (rook
contiguity). With `queen = TRUE`, touching at a single point is enough
(queen contiguity), and a region can then hang together at that point.

Anything else goes into `nb`: travel times, ferries, or the k nearest
places for data that are points. It takes an `nb` object from spdep, or
a list column as sfdep makes them.

``` r
points <- philadelphia |>
  filter(!is.na(degree)) |>
  st_point_on_surface() |>
  suppressWarnings() |>
  mutate(nb = sfdep::st_knn(geometry, k = 6))

nearest <- points |>
  geoseam(degree, k = 6, nb = nb, islands = "link", effort = 0.2, seed = 1)

glance(nearest)
#> # A tibble: 1 × 6
#>       k variance_explained border_complexity sprawl along_seams seam_pairs      
#>   <int>              <dbl>             <dbl>  <dbl>       <dbl> <list>          
#> 1     6               80.6              16.6   79.4          NA <tibble [0 × 3]>
```

With `nb` the data need no geometry at all, so a plain data frame works
as well.

Outlines that were simplified one by one, or drawn by different hands,
may not share exact edges. Then neighbours are missed, and the map falls
into many pieces. Clean the layer first, for example with
[`st_snap()`](https://r-spatial.github.io/sf/reference/geos_binary_ops.html)
or a simplification that keeps shared edges.

## Regions within groups

[`geoseam_vec()`](https://dshkol.github.io/geoseam/reference/geoseam_vec.md)
works on columns and returns a factor, so it fits into
[`mutate()`](https://dplyr.tidyverse.org/reference/mutate.html). On
grouped data it makes regions within each group:

``` r
within <- philadelphia |>
  filter(!is.na(degree), !is.na(renters)) |>
  group_by(county) |>
  mutate(region = geoseam_vec(pick(degree, renters), geometry, k = 3, min_size = 10, islands = "link", effort = 0.1)) |>
  ungroup()
#> ℹ Joined separate pieces of the map to the nearest place, by
#> row: 97 to 357.

table(within$county, within$region)
#>               
#>                  1   2   3
#>   Bucks         28  65  49
#>   Chester       51  54  10
#>   Delaware      69  46  28
#>   Montgomery   122  77  11
#>   Philadelphia  48 173 154
```

This is the same as a seam that is never crossed, except that you decide
how many regions each county gets.

## Base R

Nothing here needs the tidyverse. Names can be in quotes, also in a
variable, and so can `weight` and the column of a
[`seam()`](https://dshkol.github.io/geoseam/reference/seam.md):

``` r
city <- philadelphia[philadelphia$county == "Philadelphia", ]
variables <- c("degree", "renters")

fit <- geoseam(city, variables, k = 6, weight = "population", min_size = 100000,
  na = "omit", islands = "link", effort = 0.2, seed = 1)
#> ℹ Joined separate pieces of the map to the nearest place, by
#> row: 98 to 358.

city$region <- fit$region
plot(city["region"])
```

![Six regions of the census tracts of Philadelphia, each in its own
colour.](your-data_files/figure-html/unnamed-chunk-8-1.png)

`fit$region` is in the order of the rows, and `NA` for places left out.
`summary(fit)$regions` is a table with one row per region, and any other
summary is a matter of
[`aggregate()`](https://rdrr.io/r/stats/aggregate.html) or
[`tapply()`](https://rdrr.io/r/base/tapply.html):

``` r
tapply(city$population, city$region, sum)
#>      1      2      3      4      5      6 
#> 226844 101699 126317 207396 285611 629397
```

`st_as_sf(fit)` and `as.data.frame(fit)` return the data with a column
`.region`.

## data.table

A data.table with a geometry column is a map like any other.
[`geoseam_vec()`](https://dshkol.github.io/geoseam/reference/geoseam_vec.md)
goes with `:=`, also by group:

``` r
library(data.table)

DT <- as.data.table(philadelphia)[!is.na(degree) & !is.na(renters)]

DT[, region := geoseam_vec(.SD, geometry, k = 3, min_size = 10, islands = "link", effort = 0.1),
  by = county, .SDcols = c("degree", "renters")]

DT[, .(tracts = .N, people = sum(population)), keyby = .(county, region)][1:6]
#> Key: <county, region>
#>     county region tracts people
#>     <fctr> <fctr>  <int>  <num>
#> 1:   Bucks      1     13  55783
#> 2:   Bucks      2     80 357921
#> 3:   Bucks      3     49 213102
#> 4: Chester      1     46 207715
#> 5: Chester      2     16  79452
#> 6: Chester      3     53 229264
```

`geoseam(DT, c("degree", "renters"), k = 8)` works too, and
[`augment()`](https://generics.r-lib.org/reference/augment.html) then
returns a data.table. The fit keeps a copy of the table, so sorting or
changing yours afterwards does not disturb it. To draw or save the map,
turn the result into an sf object with `st_as_sf(fit)`.
