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

geoSEAM starts from random connected regions and keeps changing them.
The name is derived from the steps the algorithm takes: **S**plit,
**E**xchange, **A**nneal, **M**erge.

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

What the search improves is the variance explained, minus `simplicity`
times border complexity, minus `compactness` times sprawl;
[`vignette("shape-and-size")`](https://dshkol.github.io/geoseam/articles/shape-and-size.md)
shows what those are, and
[`vignette("seams")`](https://dshkol.github.io/geoseam/articles/seams.md)
how a seam changes what borders along it count for. Limits on size are
kept by a penalty that grows until they are met. The full description is
in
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
city$geoseam <- regions(simplicity = 0)
city$geoseam_default <- regions()
```

``` r
explained <- function(region) {
  within <- sum(resid(lm(x ~ factor(region)))^2)
  100 * (1 - within / sum(scale(x, scale = FALSE)^2))
}
complexity <- function(region) {
  i <- rep(seq_along(nb), lengths(nb))
  100 * mean(region[i] != region[unlist(nb)])
}

tibble(
  method = c("SKATER", "geoSEAM, default options", "geoSEAM, similarity only"),
  region = list(city$skater, city$geoseam_default, city$geoseam)
) |>
  mutate(
    variance_explained = vapply(region, explained, 0),
    border_complexity = vapply(region, complexity, 0)
  ) |>
  select(-region)
#> # A tibble: 3 × 3
#>   method                   variance_explained border_complexity
#>   <chr>                                 <dbl>             <dbl>
#> 1 SKATER                                 56.0              13.8
#> 2 geoSEAM, default options               65.6              17.4
#> 3 geoSEAM, similarity only               67.0              28.4
```

``` r
outlines <- function(column, name) {
  city |>
    group_by(region = as.integer({{ column }})) |>
    summarise(income = median(income)) |>
    mutate(method = sprintf(
      "%s\nexplains %.0f%% of the variation\nborder complexity %.0f%%",
      name, explained(pull(city, {{ column }})), complexity(pull(city, {{ column }}))
    ))
}

bind_rows(
  outlines(skater, "SKATER"),
  outlines(geoseam_default, "geoSEAM, default options"),
  outlines(geoseam, "geoSEAM, similarity only")
) |>
  mutate(method = factor(method, unique(method))) |>
  ggplot() +
  geom_sf(aes(fill = income), colour = "black", linewidth = 0.3) +
  facet_wrap(vars(method)) +
  scale_fill_viridis_c(option = "mako", direction = -1, name = "income of the median tract", labels = function(v) paste0("$", v / 1000, "k")) +
  theme_void() +
  theme(legend.position = "bottom", strip.text = element_text(size = 11, lineheight = 1.1, margin = margin(b = 6)))
```

![Philadelphia in eight regions by SKATER, by geoSEAM with its default
options, and by geoSEAM on similarity only, where the borders wind
more.](method_files/figure-html/three-maps-1.png)

Border complexity is the share of all pairs of neighbouring tracts that
a border between regions separates, so a low number means simple
borders.

The scores on these maps are calculated on the same data that was used
to make the regions. Scoring regions on the data that made them is
common, but it flatters every method. Survey estimates and yearly counts
contain chance variation, and an algorithm that searches hard will draw
some borders around it. Those borders raise the score without describing
anything lasting about the places.

The comparison below uses a stricter test, on 18 real maps, from crime
in Chicago to rainfall around the world. Each map has two sets of
measurements of the same places, for example the jobs by industry in
each census tract in 2018 and in 2019. Each method made its regions from
the first set, and those regions were scored on the second. Then the two
sets swapped roles, and the scores were averaged. A high score means
that the regions still group similar places when those places are
measured again.

| Method | How it makes regions | Average score |
|----|----|---:|
| geoSEAM, similarity only (`simplicity = 0`) |  | 56.7 |
| geoSEAM, default options |  | 54.5 |
| AZP | moves places between regions, one at a time | 54.5 |
| Ward’s method, from scikit-learn | joins two neighbouring regions, over and over, each time those that lose the least variance explained | 52.6 |
| SKATER | links all places in a tree and cuts it | 48.8 |

Each map was divided three times, into 8 regions, into 20, and into one
for every 50 places, and the score is the average. AZP gave no answer in
8 of the 104 cases, all on large maps, and the averages use the 96 that
every method finished.

- **If only similarity counts,** geoSEAM scored higher than each of the
  other three on 17 of the 18 maps.
- **With the default options** it scores the same as AZP, the best of
  the others, with simpler borders: their complexity is 21%, and that of
  AZP 33%. Complexity was compared afterwards, on the eight maps of up
  to 700 places.
- **SKATER and Ward’s method** are quicker, and good for a first look.
  For 1,000 places they take a fraction of a second, and geoSEAM about 3
  seconds. SKATER also has the simplest borders, and the lowest score.

These maps were not new to geoSEAM: it was developed further after a
first test on them. In that first test, when they were new, an early
version led AZP by 3.2 points, Ward’s method by 4.5 and SKATER by 8.8,
on similarity only. [How the test was done, every result, and what it
does not
show](https://github.com/dshkol/geoseam/blob/main/study/results/0.2.0/README.md).

## When to use something else

- **You want to find regions that exist, in noisy data.** geoSEAM always
  looks for the division that fits your numbers best, and `simplicity`
  is all that keeps it from following noise. On 20 made-up maps of one
  kind, each with twelve true regions under noise, geoSEAM came closer
  to them than Ward’s method and SKATER with its default options, and
  less close than both on similarity only. Use geoSEAM to *design*
  regions. To *discover* them, use a statistical model with a term for
  noise, which can also say that there are none.
- **You need the same answer from every program.** Ward’s method and
  SKATER have one answer, unless there are ties. geoSEAM depends on its
  seed, and on the version of the package.
- **Similarity is not the aim.** For equal populations, legal criteria
  or travel times, there is software for redistricting and for siting
  facilities.
- **The map is very large.** The search has been tried on maps of up to
  about 160,000 places, and it takes longer, the more there are. For a
  first look at a big map, Ward’s method is much quicker.

## Influences and references

The solver is not fundamentally new and is a combination of several
pre-existing solutions and ideas.

- Merging two regions and splitting them along a random tree is ReCom,
  from redistricting: DeFord, Duchin and Solomon (2021),
  [doi:10.1162/99608f92.eb30390f](https://doi.org/10.1162/99608f92.eb30390f).
  Martínez-Bernabeu, Flórez-Revuelta and Casado-Díaz (2012) merge and
  split labour market areas, and combine regions of two solutions.
- Overlaying two solutions and searching on the pieces is from graph
  partitioning: KaFFPaE, by Sanders and Schulz (2012).
- Annealing with one place moved at a time is AZP: Openshaw (1977), and
  Openshaw and Rao (1995).
- Measuring how compact a district is by how far its people live from
  its middle: Weaver and Hess (1963),
  [doi:10.2307/794769](https://doi.org/10.2307/794769).
