# How settled are the borders?

A map of regions looks equally sure of every border on it. Some borders
follow a sharp change and would be drawn again from slightly different
data. Others cross a gradual slope, and could run one place further and
explain nearly as much.
[`stability()`](https://dshkol.github.io/geoseam/reference/stability.md)
tells them apart.

``` r
library(sf)
library(dplyr)
library(ggplot2)
library(geoseam)

theme_set(theme_void())
```

``` r
city <- philadelphia |>
  filter(county == "Philadelphia") |>
  mutate(log_income = log(income), log_home = log(home_value)) |>
  filter(!is.na(log_income), !is.na(log_home))

fit <- city |>
  geoseam(c(log_income, log_home), k = 8, min_size = 15, islands = "link", effort = 0.2, seed = 1)
#> ℹ Joined separate pieces of the map to the nearest place, by row: 96 to 353 and
#>   195 to 197.
```

## Draw the regions again

[`stability()`](https://dshkol.github.io/geoseam/reference/stability.md)
adds a little noise to the data, draws the regions again, and does so
many times. `noise = 0.25` adds noise with a quarter of the standard
deviation of each variable.

``` r
settled <- stability(fit, noise = 0.25, times = 20, seed = 1, progress = FALSE)
#> ℹ Drawing the regions again 20 times takes about 40 seconds.
#>   A smaller `times` or `effort`, or more `cores`, makes it shorter.
settled
#> <geoseam stability> 8 regions drawn again 20 times
#> Noise: 0.25 of the spread of each variable
#> Places stay in their region: 86.0% of redraws on average
#> In it less than half of the time: 24 of 370 places
#> Borders come back: 71.1% of redraws on average
#> Seed: 1
```

``` r
plot(settled)
```

![Philadelphia by how often each tract keeps its region. Tracts in the
middle of regions nearly always stay, and those that move lie along some
of the borders.](stability_files/figure-html/unnamed-chunk-4-1.png)

``` r
plot(settled, type = "borders")
```

![The same map with borders drawn darker and wider the more often they
come back.](stability_files/figure-html/unnamed-chunk-4-2.png)

## Where could a place go instead?

[`augment()`](https://generics.r-lib.org/reference/augment.html) gives
the share of redraws in which each place stays in its region, `.stays`,
and the region it goes to most often otherwise. These are the places to
discuss with someone who knows the area. If they want one of them moved,
the data have little against it.

``` r
augment(settled) |>
  st_drop_geometry() |>
  filter(.stays < 40) |>
  select(geoid, income, home_value, .region, .stays, .runner_up, .runner_up_share) |>
  arrange(.stays)
#> # A tibble: 11 × 7
#>    geoid       income home_value .region .stays .runner_up .runner_up_share
#>    <chr>        <dbl>      <dbl> <fct>    <dbl> <fct>                 <dbl>
#>  1 42101027800  31273     122600 5           15 6                        70
#>  2 42101027901  43182     110800 5           20 6                        65
#>  3 42101030100  26610     139200 5           20 6                        65
#>  4 42101027700  29650      90800 5           25 6                        60
#>  5 42101028100  35591     113000 5           30 6                        55
#>  6 42101011400  33908     163200 4           35 3                        60
#>  7 42101011900  35091     118200 4           35 3                        65
#>  8 42101017000  46269     101700 5           35 4                        50
#>  9 42101024300  36364     150400 5           35 4                        35
#> 10 42101028200  32284      99400 5           35 6                        50
#> 11 42101033300  44167     216500 6           35 8                        65
```

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) has one row
for each border, as lines. It includes borders that are not on the map
but came up in a redraw, with `.drawn` as `FALSE`:

``` r
tidy(settled) |>
  st_drop_geometry() |>
  count(.drawn, often = .redraws >= 50)
#> # A tibble: 4 × 3
#>   .drawn often     n
#>   <lgl>  <lgl> <int>
#> 1 FALSE  FALSE   255
#> 2 FALSE  TRUE     18
#> 3 TRUE   FALSE    33
#> 4 TRUE   TRUE    121
```

## Use the errors you know

How much noise is right? A share of the spread is a guess. If the
figures come with standard errors, use those: `noise` takes a data frame
with a row for every place and a column for every variable.

The American Community Survey publishes margins of error for 90 percent
confidence, which are 1.645 standard errors. Our variables are
logarithms, and the standard error of a logarithm is about the standard
error divided by the value.

``` r
errors <- city |>
  st_drop_geometry() |>
  transmute(
    log_income = income_moe / 1.645 / income,
    log_home = home_value_moe / 1.645 / home_value
  )

survey <- stability(fit, noise = errors, times = 20, seed = 1, progress = FALSE)
#> ℹ Drawing the regions again 20 times takes about 40 seconds.
#>   A smaller `times` or `effort`, or more `cores`, makes it shorter.

bind_rows(glance(settled), glance(survey)) |>
  mutate(noise = c("a quarter of the spread", "survey errors"), .before = 1)
#> # A tibble: 2 × 5
#>   noise                   times stays under_half borders_return
#>   <chr>                   <int> <dbl>      <int>          <dbl>
#> 1 a quarter of the spread    20  86.0         24           71.1
#> 2 survey errors              20  84.4         35           69.4
```

On this map a quarter of the spread turns out to be close to the error
of the survey. With the errors the question becomes a concrete one: had
the survey happened to ask other households, which borders would still
be there?

``` r
plot(survey, type = "borders")
```

![Borders drawn darker and wider the more often they come back when the
survey errors are used as
noise.](stability_files/figure-html/unnamed-chunk-8-1.png)

## What the shares mean

They are percentages of redraws at the noise you chose, and not the
chance that a border is right. More noise makes everything look less
settled. With 20 redraws, a share near 50 percent is uncertain by about
22 points either way; with 200, by about 7.

A border can also come back every time for a reason that is not in the
data: a minimum size, a seam that is never crossed, or a narrow neck in
the map.

Every redraw is a full search, so this is the slowest thing in the
package. Fifty redraws take about fifty times as long as the fit. A
message says how long to expect when it is more than half a minute, a
progress bar shows the time left, and `cores` helps.
