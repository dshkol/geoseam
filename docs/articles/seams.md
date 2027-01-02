# Borders along counties, rivers and earlier regions

Regions are often used beside lines that already exist: counties that
report the figures, a river with few bridges, or the regions everyone
has worked with for ten years. A *seam* draws borders towards such
lines.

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

regions <- function(..., data = tracts) {
  geoseam(data, c(log_income, degree, renters), k = 8, min_size = 30, ..., islands = "link", effort = 0.3, seed = 1)
}

counties <- philadelphia |>
  group_by(county) |>
  summarise()
```

## Along county lines

A seam can be a column of the data. The border between two tracts is on
the seam when they are in different counties.

``` r
plain <- regions()
along <- regions(seams = seam(county, strength = 2))
strict <- regions(seams = seam(county, never_cross = TRUE))
#> ℹ Joined separate pieces of the map to the nearest place on the same side of
#>   the seams that are never crossed, by row: 707 to 967 and 808 to 810.
```

``` r
outlines <- bind_rows(
  mutate(tidy(plain), map = "1. No seam"),
  mutate(tidy(along), map = "2. Preferred, strength 2"),
  mutate(tidy(strict), map = "3. Never crossed")
)

ggplot(outlines) +
  geom_sf(aes(fill = degree), colour = "black", linewidth = 0.3) +
  geom_sf(data = counties, fill = NA, colour = "#D9480F", linewidth = 0.6) +
  facet_wrap(vars(map)) +
  scale_fill_viridis_c(option = "mako", direction = -1, name = "degree, %") +
  theme(legend.position = "bottom")
```

![Three maps of eight regions with county lines in orange: without a
seam, with a preference for county lines, and with county lines never
crossed.](seams_files/figure-html/unnamed-chunk-4-1.png)

The county lines are drawn in orange. `along_seams` is the percentage of
region borders that lie on a seam, and `seam_pairs` counts the
neighbouring pairs each seam separates and how many of those are
borders:

``` r
bind_rows(glance(plain), glance(along), glance(strict)) |>
  mutate(map = c("no seam", "preferred", "never crossed"), .before = 1) |>
  select(map, variance_explained, border_complexity, along_seams)
#> # A tibble: 3 × 4
#>   map           variance_explained border_complexity along_seams
#>   <chr>                      <dbl>             <dbl>       <dbl>
#> 1 no seam                     63.2              17.7        NA  
#> 2 preferred                   63.0              18.2        21.3
#> 3 never crossed               49.0              13.2        49.4

glance(along)$seam_pairs[[1]]
#> # A tibble: 1 × 3
#>   seam   pairs  used
#>   <chr>  <int> <int>
#> 1 county   174   103
```

A preference gives up little here, because many borders can move to a
county line without explaining much less. The ban gives up a great deal:
with eight regions for five counties, there are only three left to
divide counties with. Ask for more regions when a seam may not be
crossed.

## How strong?

geoseam keeps borders simple, and `strength` makes an exception for the
seam:

- **At 0** the seam makes no difference.
- **At 1**, the default, the search does not hold borders along the seam
  against a division: it keeps only the other borders simple. The
  `border_complexity` it reports still counts them all.
- **Around 2** the seam is clearly preferred, because borders along it
  count in a division’s favour.
- **From about 4** the seam can outweigh the data. Look for thin strips
  along it whose places have little in common.
- **`never_cross = TRUE`** rules out any region with places on both
  sides.

How much border complexity counts at all is set by `simplicity`. A
preferred seam needs it to be above 0, and
[`geoseam()`](https://dshkol.github.io/geoseam/reference/geoseam.md)
stops if it is not. `never_cross` works without.

These steps are a rule of thumb. Several seams can be given in a
[`list()`](https://rdrr.io/r/base/list.html); where they meet, the
strongest counts.

## Close to the regions you had

Regions made afresh each year change more than the places do, and every
change breaks comparisons with earlier years. Taking the old regions as
a seam keeps borders where they were unless the new figures give a good
reason to move them.

As an example, take the regions made from income, education and renting
as the old ones, and make new ones from home values and age.

``` r
update <- tracts |>
  mutate(before = augment(plain)$.region, log_home = log(home_value)) |>
  filter(!is.na(log_home), !is.na(age))

redraw <- function(...) {
  geoseam(update, c(log_home, age), k = 8, min_size = 30, ..., islands = "link", effort = 0.3, seed = 1)
}
fresh <- redraw()
kept <- redraw(seams = seam(before, strength = 2))

on_old_borders <- function(fit) {
  nb <- st_relate(update, pattern = "F***1****")
  i <- rep(seq_along(nb), lengths(nb))
  j <- unlist(nb)
  new <- augment(fit)$.region
  100 * mean((new[i] != new[j])[update$before[i] != update$before[j]])
}

tibble(
  regions = c("made afresh", "old ones as a seam"),
  variance_explained = c(glance(fresh)$variance_explained, glance(kept)$variance_explained),
  old_borders_kept = c(on_old_borders(fresh), on_old_borders(kept))
)
#> # A tibble: 2 × 3
#>   regions            variance_explained old_borders_kept
#>   <chr>                           <dbl>            <dbl>
#> 1 made afresh                      62.4             37.7
#> 2 old ones as a seam               61.4             69.6
```

## Rivers and roads

A seam can also be a map layer of polygons or lines: an `sf` object with
a CRS, read for example with
[`st_read()`](https://r-spatial.github.io/sf/reference/st_read.html).
How a layer is read depends on its shape:

- **Polygons are areas,** such as counties. What matters is which
  polygon a place is in, and the seam runs where that changes.
- **Lines are barriers,** such as roads. What matters is which side of
  the line a place is on.

A wide river can be either, because many maps draw it as a long, thin
polygon that covers the water. Read as an area, the river would be
treated like a county, and tracts on both banks that touch the water
could be put in it together. To have it separate the two banks instead,
say that it is a barrier: `as = "barrier"`. A message suggests this if a
layer looks like a river.

Think first about whether the river *must* divide the regions, for
instance because crews cannot cross it. If so, use `never_cross`. A
preference only moves borders towards the water, and the regions will
usually explain a little less.

``` r
across <- regions(seams = seam(schuylkill, as = "barrier", never_cross = TRUE))

ggplot(tidy(across)) +
  geom_sf(aes(fill = degree), colour = "black", linewidth = 0.3) +
  geom_sf(data = schuylkill, fill = "deepskyblue", colour = "deepskyblue", linewidth = 0.8) +
  scale_fill_viridis_c(option = "mako", direction = -1, name = "degree, %")
```

![Eight regions around Philadelphia, none of which lies on both sides of
the Schuylkill, drawn in
blue.](seams_files/figure-html/unnamed-chunk-7-1.png)

Keep to a few main lines. A dense network of streets separates nearly
every pair of places, and guides nothing.
