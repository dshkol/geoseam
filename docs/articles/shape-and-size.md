# Shape, size and number of regions

The best regions on paper are often no use in practice: they wind around
single places, one holds half the population, or there are too many to
work with. This vignette is about the options that settle such things,
and about finding out what each of them costs.

``` r
library(sf)
library(dplyr)
library(ggplot2)
library(geoseam)

theme_set(theme_void())
```

``` r
tracts <- philadelphia |>
  mutate(log_income = log(income)) |>
  filter(!is.na(income), !is.na(degree), !is.na(renters))

regions <- function(..., effort = 0.3) {
  geoseam(tracts, c(log_income, degree, renters), ..., islands = "link", effort = effort, seed = 1)
}
```

`regions()` saves repeating the data and the variables. The low `effort`
keeps this page quick to build.

## Simpler shapes

Asked only for places that are alike, the search winds borders around
single tracts to gain a sliver of similarity. So every border has a
price, `compactness`. At the default of 0.4, another one percent of
neighbouring pairs is separated only if that explains at least 0.4
points more of the variation. At 0 only similarity counts.

``` r
prices <- c(0, 0.4, 1, 2)
fits <- lapply(prices, \(price) regions(k = 8, min_size = 30, compactness = price))

outlines <- Map(\(fit, price) mutate(tidy(fit), price = paste("compactness", price)), fits, prices) |>
  bind_rows()

ggplot(outlines) +
  geom_sf(aes(fill = degree), colour = "black", linewidth = 0.3) +
  facet_wrap(vars(price)) +
  scale_fill_viridis_c(option = "mako", direction = -1, name = "degree, %") +
  theme(legend.position = "bottom")
```

![Four maps of eight regions at compactness 0, 0.4, 1 and 2. The borders
wind less as the price goes up, and at 2 the suburbs are one
region.](shape-and-size_files/figure-html/unnamed-chunk-3-1.png)

``` r
fits |>
  lapply(glance) |>
  bind_rows() |>
  transmute(compactness = prices, variance_explained, borders_cut)
#> # A tibble: 4 × 3
#>   compactness variance_explained borders_cut
#>         <dbl>              <dbl>       <dbl>
#> 1         0                 66.2       29.6 
#> 2         0.4               63.2       17.7 
#> 3         1                 58.6       11.4 
#> 4         2                 52.0        7.14
```

Much of the winding can go at little cost, because the first borders to
disappear are those that explained least. The default is a judgement
that gave readable maps in our trials, and not a derived or best value.
Try a few prices and look at the maps.

`border = "length"` prices each border by its length and not as one pair
of neighbours. It matters where places differ a lot in size, as large
rural tracts and small city ones do.

## Regions of a certain size

`min_size` and `max_size` count places, unless `weight` names something
else to count. For planning that is usually population:

``` r
districts <- regions(k = 12, weight = population, min_size = 250000, max_size = 450000)

tidy(districts) |>
  st_drop_geometry() |>
  select(.region, .places, .size, log_income, degree, renters)
#> # A tibble: 12 × 6
#>    .region .places  .size log_income degree renters
#>    <fct>     <int>  <dbl>      <dbl>  <dbl>   <dbl>
#>  1 1            80 353395       11.2   27.2    31.6
#>  2 2            61 276380       11.7   59.0    12.8
#>  3 3           102 399826       11.6   55.1    19.4
#>  4 4            63 253450       11.3   34.8    26.1
#>  5 5           105 449313       11.7   67.3    26.7
#>  6 6            61 251154       11.1   31.7    42.5
#>  7 7           101 428239       11.4   42.1    19.2
#>  8 8           110 414693       10.6   18.5    50.7
#>  9 9            83 384251       10.9   30.5    39.5
#> 10 10           71 368004       10.6   17.4    38.6
#> 11 11           78 266727       11.1   67.3    61.7
#> 12 12           69 260053       10.1   12.3    59.1
```

`weight` only counts towards the limits. It does not make populous
tracts more important in the comparison.

If no division meets the conditions,
[`geoseam()`](https://dshkol.github.io/geoseam/reference/geoseam.md)
says which ones clash instead of returning something close:

``` r
regions(k = 12, weight = population, min_size = 400000)
#> Error in `geoseam()`:
#> ! No division into 12 regions can meet these conditions.
#> ✖ The reason: the lower limit on weight leaves room for at most 10 regions,
#>   fewer than the 12 asked for.
```

## How many regions

geoseam does not choose the number for you, because the data rarely do.
More regions always explain more, so a curve of variance explained keeps
rising:

``` r
numbers <- c(2, 4, 6, 8, 12, 16, 24, 32)

curve <- lapply(numbers, \(k) glance(regions(k = k, min_size = 0, effort = 0.1))) |>
  bind_rows()

ggplot(curve, aes(k, variance_explained)) +
  geom_line() +
  geom_point() +
  labs(x = "number of regions", y = "variance explained, %") +
  theme_minimal()
```

![Variance explained against the number of regions, rising steeply up to
about six regions and slowly after
that.](shape-and-size_files/figure-html/unnamed-chunk-7-1.png)

Such a curve shows where extra regions begin to add little. What the
regions are for usually says more: how many field offices there are, or
how many people one region must have for its rates to be reliable.

In that second case give a range. With a limit on size, the search picks
the number that does best within it:

``` r
regions(k = c(5, 20), weight = population, min_size = 200000)
#> <geoseam> 17 regions from 984 places
#> Variables: log_income, degree, renters
#> Variance explained: 67.7%
#> Borders cut: 21.4%
#> Region sizes: 200,152 to 430,827
#> Search: effort 0.3, seed 1
```

## What did that cost?

[`compare_options()`](https://dshkol.github.io/geoseam/reference/compare_options.md)
makes the regions again without each option in turn. `gain` is what
leaving the option out would explain in addition, and `moved` is the
share of tracts that would change region.

``` r
compare_options(districts)
#> # A tibble: 4 × 6
#>   without         k variance_explained  gain borders_cut moved
#>   <chr>       <int>              <dbl> <dbl>       <dbl> <dbl>
#> 1 nothing        12               64.5  0           18.8   0  
#> 2 compactness    12               68.4  3.88        33.6  30.2
#> 3 min_size       12               65.9  1.38        18.9  32.6
#> 4 max_size       12               65.6  1.03        19.8  19.4
```

Small differences are partly chance, more so at a low `effort`.
