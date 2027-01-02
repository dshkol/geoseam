# Shape, size and number of regions

The best regions on paper are often no use in practice: they wind around
single places, one holds half the population, or there are too many to
work with. This vignette is about the options that settle such things,
and about finding out how much similarity each of them gives up.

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

## Simple borders

Asked only for places that are alike, the search winds borders around
single tracts to gain a sliver of similarity. **Border complexity**
measures that: it is the share of all pairs of neighbouring tracts that
a border between regions separates. A border that winds separates more
pairs than a straight one. Here’s a simple example with 16 squares in
two regions of eight, showing how swapping just a pair of positions can
double border complexity.

    straight        winding
    1 1 2 2         1 1 2 2
    1 1 2 2         1 2 2 2
    1 1 2 2         1 1 1 2
    1 1 2 2         1 1 2 2

    4 of 24 pairs   8 of 24 pairs
    17%             33%

`simplicity` sets how strongly complexity is kept down. At the default
of 0.4, one more percentage point of it has to explain at least 0.4
points more of the variation. At 0 only similarity counts.

``` r
values <- c(0, 0.4, 1, 2)
fits <- lapply(values, \(v) regions(k = 8, min_size = 30, simplicity = v))

outlines <- Map(\(fit, v) mutate(tidy(fit), option = paste("simplicity", v)), fits, values) |>
  bind_rows()

ggplot(outlines) +
  geom_sf(aes(fill = degree), colour = "black", linewidth = 0.3) +
  facet_wrap(vars(option)) +
  scale_fill_viridis_c(option = "mako", direction = -1, name = "degree, %") +
  theme(legend.position = "bottom")
```

![Four maps of eight regions at simplicity 0, 0.4, 1 and 2. The borders
wind less as it goes up, and at 2 the suburbs are one
region.](shape-and-size_files/figure-html/unnamed-chunk-3-1.png)

``` r
fits |>
  lapply(glance) |>
  bind_rows() |>
  transmute(simplicity = values, variance_explained, border_complexity)
#> # A tibble: 4 × 3
#>   simplicity variance_explained border_complexity
#>        <dbl>              <dbl>             <dbl>
#> 1        0                 66.2             29.6 
#> 2        0.4               63.2             17.7 
#> 3        1                 58.6             11.4 
#> 4        2                 52.0              7.14
```

Much of the winding can go without explaining much less, because the
first borders to disappear are those that explained least. The default
of 0.4 worked well in development testing but is somewhat arbitrary and
your mileage may vary. Try a few values and look at the maps.

More regions need more borders, so compare border complexity only
between maps with the same number of regions. With `border = "length"`
each border counts by its length and not as one pair of neighbours. It
matters where places differ a lot in size, as large rural tracts and
small city ones do.

## Compact regions

Simple borders are not the same as compact regions. A region can have a
smooth outline and still be long, or wrap around the others, as the
largest one does in the first map below. **Sprawl** measures that: how
far tracts lie from the middle of their region, as the average squared
distance, in percent of what it is with the whole map as one region.
`compactness` sets how strongly it is kept down.

``` r
values <- c(0, 0.5, 2)
fits <- lapply(values, \(v) regions(k = 12, min_size = 20, compactness = v))

Map(\(fit, v) mutate(tidy(fit), option = paste("compactness", v)), fits, values) |>
  bind_rows() |>
  ggplot() +
  geom_sf(aes(fill = degree), colour = "black", linewidth = 0.3) +
  facet_wrap(vars(option)) +
  scale_fill_viridis_c(option = "mako", direction = -1, name = "degree, %") +
  theme(legend.position = "bottom")
```

![Three maps of twelve regions at compactness 0, 0.5 and 2. At 0 one
region wraps around the city; at 0.5 it is in separate parts, and at 2
the regions are
rounder.](shape-and-size_files/figure-html/unnamed-chunk-5-1.png)

``` r
fits |>
  lapply(glance) |>
  bind_rows() |>
  transmute(compactness = values, variance_explained, border_complexity, sprawl)
#> # A tibble: 3 × 4
#>   compactness variance_explained border_complexity sprawl
#>         <dbl>              <dbl>             <dbl>  <dbl>
#> 1         0                 66.9              18.3   54.2
#> 2         0.5               63.2              16.5   15.9
#> 3         2                 55.2              13.9   11.5
```

It is 0 unless you ask for it, because it can give up a lot of
similarity, and because a ring of like suburbs may really be a ring.
Start at 0.5. On five maps we tried, that explained 1 to 4 points less,
and values above 2 brought sprawl down little further.

Every tract counts the same, whatever its area, and large regions count
for more than small ones, so `compactness` also favours regions of
similar extent. It says nothing about whether districts are fair:
compact ones can be drawn to favour somebody too.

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

If it finds no division that meets the conditions,
[`geoseam()`](https://dshkol.github.io/geoseam/reference/geoseam.md)
stops instead of returning something close. Where it can tell beforehand
that there is none, it says why:

``` r
regions(k = 12, weight = population, min_size = 400000)
#> Error in `geoseam()`:
#> ! No division into 12 regions can meet these conditions.
#> ✖ The reason: the lower limit on weight leaves room for at most 10 regions,
#>   fewer than the 12 asked for.
```

## How many regions

geoseam does not choose the number for you, because the data rarely do.
More regions can nearly always explain more, so a curve of variance
explained keeps rising:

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
that.](shape-and-size_files/figure-html/unnamed-chunk-9-1.png)

Such a curve shows where extra regions begin to add little. What the
regions are for usually says more: how many field offices there are, or
how many people one region must have for its rates to be reliable.

In that second case give a range. With a limit on size, the search picks
the number with the best score: variance explained, less `simplicity`
times border complexity. More regions also need more borders, so it can
stop short of the highest number:

``` r
regions(k = c(5, 20), weight = population, min_size = 200000)
#> <geoseam> 17 regions from 984 places
#> Variables: log_income, degree, renters
#> Variance explained: 67.7%
#> Border complexity: 21.4%
#> Sprawl: 14.9% of the whole map's
#> Region sizes: 200,152 to 430,827 in weight
#> Search: effort 0.3, seed 1
```

## What did that give up?

[`compare_options()`](https://dshkol.github.io/geoseam/reference/compare_options.md)
makes the regions again without each option in turn. `gain` is what
leaving the option out would explain in addition, and `moved` is the
share of tracts that would change region.

``` r
compare_options(districts)
#> # A tibble: 4 × 7
#>   without        k variance_explained  gain border_complexity sprawl moved
#>   <chr>      <int>              <dbl> <dbl>             <dbl>  <dbl> <dbl>
#> 1 nothing       12               64.5  0                 18.8   25.8   0  
#> 2 simplicity    12               68.4  3.88              33.6   34.0  30.2
#> 3 min_size      12               65.9  1.38              18.9   32.8  32.6
#> 4 max_size      12               65.6  1.03              19.8   28.8  19.4
```

Small differences are partly chance, more so at a low `effort`.
