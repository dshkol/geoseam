# Get started with geoseam

geoseam divides a map into connected regions whose places are as alike
as possible. You bring an sf object with one row per place, name the
variables that should count, and say how many regions you want.

``` r
library(sf)
library(dplyr)
library(ggplot2)
library(geoseam)

theme_set(theme_void())
```

The package comes with the 998 census tracts of Philadelphia and four
counties around it.

``` r
philadelphia
#> Simple feature collection with 998 features and 12 fields
#> Geometry type: MULTIPOLYGON
#> Dimension:     XY
#> Bounding box:  xmin: 402673 ymin: 4397207 xmax: 523662 ymax: 4495326
#> Projected CRS: NAD83 / UTM zone 18N
#> # A tibble: 998 × 13
#>    geoid       county population income income_moe  rent rent_moe home_value
#>  * <chr>       <fct>       <dbl>  <dbl>      <dbl> <dbl>    <dbl>      <dbl>
#>  1 42017100102 Bucks        2809  66638       8789  1391       24     275000
#>  2 42017100103 Bucks        2421  61141       8726   897       56     221200
#>  3 42017100104 Bucks        4730  47821       6981  1043       55     302600
#>  4 42017100105 Bucks        3215  57986      10644   856       34     269700
#>  5 42017100201 Bucks        4719  70510       6455  1119      321     247900
#>  6 42017100206 Bucks        5252  77990       7810  1439       77     315300
#>  7 42017100207 Bucks        4209  43099       4682    NA       NA     267500
#>  8 42017100208 Bucks        5640  46768       8360  1066       61     237500
#>  9 42017100209 Bucks        9528  65132       7198  1250       75     288100
#> 10 42017100210 Bucks        7261  86779       9334  1188      810     251100
#> # ℹ 988 more rows
#> # ℹ 5 more variables: home_value_moe <dbl>, age <dbl>, degree <dbl>,
#> #   renters <dbl>, geometry <MULTIPOLYGON [m]>
```

## Make the regions

Variables are chosen as in
[`select()`](https://dplyr.tidyverse.org/reference/select.html), or by a
character vector such as `c("degree", "renters")`, and `k` is the number
of regions. Incomes are skewed, so we take their logarithm. All
variables are given the same spread before places are compared.

``` r
tracts <- philadelphia |>
  mutate(log_income = log(income))

fit <- tracts |>
  geoseam(c(log_income, degree, renters),
    k = 8, min_size = 30,
    na = "omit", islands = "link", seed = 1
  )

fit
#> <geoseam> 8 regions from 984 places
#> Variables: log_income, degree, renters
#> Variance explained: 63.3%
#> Border complexity: 17.9%
#> Sprawl: 68.1% of the whole map's
#> Region sizes: 30 to 265 places
#> Left out for missing values: 14 places
#> Search: effort 1, seed 1
```

Three of the options deal with things most real maps have:

- `na = "omit"` leaves out the tracts with missing values, here mostly
  tracts where nobody lives. Without it,
  [`geoseam()`](https://dshkol.github.io/geoseam/reference/geoseam.md)
  stops and names the rows.
- `islands = "link"` joins separate pieces of the map to the nearest
  place. Leaving tracts out can cut others off.
- `min_size = 30` keeps every region at 30 tracts or more. There is no
  minimum by default, so a few unusual tracts can become a region of
  their own. A message then names the very small ones.

## Read the result

`fit$region` has the region of each row, in the order of your data, and
`plot(fit)` draws the map. `st_as_sf(fit)` returns the whole map with a
column `.region`.

Three functions known from the broom package return the results as
tables: [`augment()`](https://generics.r-lib.org/reference/augment.html)
your data with `.region`, like
[`st_as_sf()`](https://r-spatial.github.io/sf/reference/st_as_sf.html);
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) one row per
region; and
[`glance()`](https://generics.r-lib.org/reference/glance.html) one row
for the whole fit.

``` r
tidy(fit)
#> Simple feature collection with 8 features and 7 fields
#> Geometry type: GEOMETRY
#> Dimension:     XY
#> Bounding box:  xmin: 402673 ymin: 4397207 xmax: 520514 ymax: 4495326
#> Projected CRS: NAD83 / UTM zone 18N
#> # A tibble: 8 × 8
#>   .region .places .size .variation log_income degree renters
#>   <fct>     <int> <dbl>      <dbl>      <dbl>  <dbl>   <dbl>
#> 1 1           167   167      5.90        10.8   25.0    38.2
#> 2 2           265   265     10.5         11.3   34.1    28.4
#> 3 3            49    49      0.839       11.7   60.2    11.1
#> 4 4           220   220      7.69        11.6   61.3    20.5
#> 5 5            91    91      3.05        10.5   16.8    52.7
#> 6 6            30    30      1.69        11.1   40.6    48.5
#> 7 7            79    79      4.77        11.1   67.1    61.5
#> 8 8            83    83      2.28        10.1   12.5    56.5
#> # ℹ 1 more variable: geometry <GEOMETRY [m]>
glance(fit)
#> # A tibble: 1 × 6
#>       k variance_explained border_complexity sprawl along_seams seam_pairs      
#>   <int>              <dbl>             <dbl>  <dbl>       <dbl> <list>          
#> 1     8               63.3              17.9   68.1          NA <tibble [0 × 3]>
```

`variance_explained` says how much of the variation between tracts is
between regions and not inside them. `border_complexity` is the
percentage of all pairs of neighbours that a border separates, and is
lower when borders are simple. `sprawl` is lower when regions are
compact, and is 100 for the whole map as one region.
[`vignette("shape-and-size")`](https://dshkol.github.io/geoseam/articles/shape-and-size.md)
is about both.

`.variation` in the first table is the variation left inside each
region, in percent of all there is. Together with `variance_explained`
it adds up to 100, so a high value points to the regions that are least
alike inside.

For an sf object
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) has the
outlines of the regions too, so they can be drawn over any other map.

``` r
ggplot(tracts) +
  geom_sf(aes(fill = income), colour = NA) +
  geom_sf(data = tidy(fit), fill = NA, colour = "black", linewidth = 0.5) +
  scale_fill_viridis_c(option = "mako", direction = -1, na.value = "grey85", name = "income, $")
```

![Household income by census tract around Philadelphia, with the borders
of eight regions drawn over
it.](geoseam_files/figure-html/unnamed-chunk-5-1.png)

The regions are a factor like any other. Here they are described by a
few figures that had no part in making them:

``` r
augment(fit) |>
  st_drop_geometry() |>
  filter(!is.na(.region)) |>
  group_by(.region) |>
  summarise(
    tracts = n(),
    people = sum(population),
    age = median(age),
    home_value = median(home_value, na.rm = TRUE),
    rent = median(rent, na.rm = TRUE)
  )
#> # A tibble: 8 × 6
#>   .region tracts  people   age home_value  rent
#>   <fct>    <int>   <dbl> <dbl>      <dbl> <dbl>
#> 1 1          167  794522  37.2     183600 1042.
#> 2 2          265 1112286  40.7     251500 1150 
#> 3 3           49  213102  47.4     445700 1786.
#> 4 4          220  920535  42.8     373100 1435 
#> 5 5           91  346553  32.9      89300  907 
#> 6 6           30  111883  35.2     249000 1229 
#> 7 7           79  270970  33.3     369600 1396 
#> 8 8           83  335634  33.2      75000  851
```

## Run it again

The search is random. With the same `seed` it gives the same regions on
the same installation; without one it draws a seed from R’s generator,
so [`set.seed()`](https://rdrr.io/r/base/Random.html) works too.

`effort` sets how long it searches. The default of 1 takes about three
seconds for a map of this size. Lower it while trying things out, and go
back to 1, or higher, for a map you will use. Longer searches find
slightly better regions on average, though a single quick one can be
lucky. If the regions matter, try a few seeds: borders that change with
the seed were never firm.

## Before you believe a region

geoseam divides data without any regions in it just as readily, and a
high share of variance explained does not show that the regions are
real.
[`stability()`](https://dshkol.github.io/geoseam/reference/stability.md)
shows which borders depend on small details of the data. A second
measurement of the same places, such as another year, is a better test
still.

## Where to go next

- [`vignette("shape-and-size")`](https://dshkol.github.io/geoseam/articles/shape-and-size.md):
  simple borders, compact regions, limits on population, and how many
  regions to ask for.
- [`vignette("seams")`](https://dshkol.github.io/geoseam/articles/seams.md):
  borders that follow counties, a river or last year’s regions.
- [`vignette("stability")`](https://dshkol.github.io/geoseam/articles/stability.md):
  how settled each border and each place is.
- [`vignette("your-data")`](https://dshkol.github.io/geoseam/articles/your-data.md):
  missing values, islands, your own neighbours, regions within groups,
  and base R and data.table.
- [`vignette("method")`](https://dshkol.github.io/geoseam/articles/method.md):
  how the search works, how it compares, and when to use something else.
