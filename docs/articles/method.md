# How geoSEAM works, and when to use something else

## The problem

Give every place a region, so that each region is connected and the
places in it are as alike as possible. “Alike” is measured by the sum of
squared distances to the average of the region, over all variables,
which is what Ward’s method, SKATER and k-means use too. The number of
possible divisions is far too large to try them all, so every method
searches for a good one.

Many methods decide once and never look back. SKATER cuts a tree of
neighbours branch by branch, and Ward’s method joins regions two by two.
An early choice that turns out badly stays in the answer.

## The search

geoSEAM starts from random connected regions and keeps changing them. It
is named after its moves: **s**plit, **e**xchange, **a**nneal,
**m**erge.

- **Exchange.** One place on a border moves to the region next door.
- **Merge.** Two neighbouring regions become one.
- **Split.** One region is cut in two, at the best link of a random tree
  that favours links between similar places.
- **Anneal.** Changes for the worse are accepted now and then, often at
  first and hardly at all by the end, so the search can leave a mediocre
  answer behind.

Exchanges tidy up borders. Merges and splits move whole regions to
another part of the map, which would take a great many exchanges.
Several searches are run, and good answers are then combined: where two
of them agree is kept, and the search goes on with the rest.

Borders have a price, set by `compactness`, and limits on size are kept
by a penalty that grows until they are met. The full description is in
[design/algorithm.md](https://github.com/dshkol/geoseam/blob/main/design/algorithm.md).

## An example beside SKATER

SKATER is available in spdep, so the two can be compared on the same
tracts, variables and number of regions. We use the largest connected
part of the city, because SKATER needs a map in one piece.

``` r
library(sf)
library(dplyr)
library(ggplot2)
library(geoseam)

city <- philadelphia |>
  filter(county == "Philadelphia", !is.na(income), !is.na(degree), !is.na(renters)) |>
  mutate(log_income = log(income))
piece <- spdep::n.comp.nb(spdep::poly2nb(city, queen = FALSE))$comp.id
city <- filter(city, piece == which.max(tabulate(piece)))

x <- city |>
  st_drop_geometry() |>
  select(log_income, degree, renters) |>
  scale()
nb <- spdep::poly2nb(city, queen = FALSE)

set.seed(1)
tree <- spdep::mstree(spdep::nb2listw(nb, spdep::nbcosts(nb, x), style = "B"))
city$skater <- spdep::skater(tree[, 1:2], x, ncuts = 7, crit = 5)$groups

regions <- function(...) {
  fit <- geoseam(city, c(log_income, degree, renters), k = 8, min_size = 5, ..., effort = 0.5, seed = 1)
  augment(fit)$.region
}
city$geoseam <- regions(compactness = 0)
city$geoseam_default <- regions()
```

``` r
explained <- function(region) {
  within <- sum(resid(lm(x ~ factor(region)))^2)
  100 * (1 - within / sum(scale(x, scale = FALSE)^2))
}
cut <- function(region) {
  i <- rep(seq_along(nb), lengths(nb))
  100 * mean(region[i] != region[unlist(nb)])
}

tibble(
  method = c("SKATER", "geoSEAM, compactness 0", "geoSEAM, compactness 0.4"),
  region = list(city$skater, city$geoseam, city$geoseam_default)
) |>
  mutate(
    variance_explained = vapply(region, explained, 0),
    borders_cut = vapply(region, cut, 0)
  ) |>
  select(-region)
#> # A tibble: 3 × 3
#>   method                   variance_explained borders_cut
#>   <chr>                                 <dbl>       <dbl>
#> 1 SKATER                                 56.0        13.8
#> 2 geoSEAM, compactness 0                 67.0        28.4
#> 3 geoSEAM, compactness 0.4               65.6        17.4
```

``` r
outlines <- function(column, name) {
  city |>
    group_by(region = as.integer({{ column }})) |>
    summarise(income = median(income)) |>
    mutate(method = name)
}

bind_rows(
  outlines(skater, "1. SKATER"),
  outlines(geoseam, "2. geoSEAM, compactness 0"),
  outlines(geoseam_default, "3. geoSEAM, compactness 0.4")
) |>
  ggplot() +
  geom_sf(aes(fill = income), colour = "black", linewidth = 0.3) +
  facet_wrap(vars(method)) +
  scale_fill_viridis_c(option = "mako", direction = -1, name = "median income, $") +
  theme_void() +
  theme(legend.position = "bottom")
```

![Philadelphia in eight regions, by SKATER, by geoSEAM without a price
on borders and by geoSEAM with the default
price.](method_files/figure-html/unnamed-chunk-3-1.png)

One map proves little. This version was also run on 18 real maps of 160
to 10,849 places, from crime and crops to rainfall, each measured twice.
Regions were made from one measurement and scored on the other. The
table shows how much less variation geoSEAM leaves inside regions, in
points of all the variation, with 95 percent intervals:

| geoSEAM against | No price on borders | Maps ahead | Default options | Maps ahead |
|----|---:|---:|---:|---:|
| AZP annealing started from REDCAP | 2.2 \[1.4, 3.1\] | 17 of 18 | 0.0 \[-0.5, 0.5\] | 8 of 18 |
| Ward’s method with neighbours | 4.6 \[3.3, 5.9\] | 17 of 18 | 2.4 \[1.5, 3.3\] | 17 of 18 |
| SKATER | 8.9 \[6.4, 11.4\] | 17 of 18 | 6.7 \[4.4, 9.1\] | 18 of 18 |

The default options give up some similarity for simpler shapes. They end
level with AZP, the strongest of the three, while separating about 21
percent of neighbouring pairs instead of 33 on the eight smaller maps
where this was counted. If only similarity counts for you, set
`compactness = 0`.

The solver was developed further after these maps had first been used,
so this shows that it kept its lead, and not how it would do on maps
nobody has seen. That was the first test, of version 0.1.0, which gave
the same order. All runs, conditions and limits are in
[study/results](https://github.com/dshkol/geoseam/tree/main/study/results).

## When to use something else

- **You want to find regions that exist, in noisy data.** geoSEAM looks
  for the division that fits your numbers best, noise included. On
  generated maps with distinct regions hidden under noise, Ward’s method
  with neighbours came closer to the true regions than an early version
  of geoSEAM did, and longer searches came less close. Use geoSEAM to
  *design* regions. To *discover* them, use Ward’s method or a
  statistical model with a term for noise.
- **You need the same answer from every program.** Ward’s method and
  SKATER have one answer. geoSEAM depends on its seed, and on the
  version of the package.
- **Similarity is not the aim.** For equal populations, legal criteria
  or travel times, there is software for redistricting and for siting
  facilities.
- **The map is very large.** The search has been tried on maps of up to
  about 160,000 places, and it takes longer, the more there are. For a
  first look at a big map, Ward’s method is much quicker.

## What is borrowed

None of the parts is new.

- Merging two regions and splitting them along a random tree is ReCom,
  from redistricting: DeFord, Duchin and Solomon (2021),
  [doi:10.1162/99608f92.eb30390f](https://doi.org/10.1162/99608f92.eb30390f).
  Martínez-Bernabeu, Flórez-Revuelta and Casado-Díaz (2012) merge and
  split labour market areas, and combine regions of two solutions.
- Overlaying two solutions and searching on the pieces is from graph
  partitioning: KaFFPaE, by Sanders and Schulz (2012).
- Annealing with one place moved at a time is AZP: Openshaw (1977), and
  Openshaw and Rao (1995).
