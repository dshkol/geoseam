# Library design: one core, R first, Python after

The rule for the R package: "maximize compatibilty with sf+tidy workflows".

## Layout
- `core/src/`: the C++ core. Numbers in, numbers out. No files, JSON, zlib, printing, exits, global state or machine-specific settings.
- `core/cli/`: the present command line (JSON, gzip) on top of the core, kept for the benchmark.
- `r/`: the R package `geoseam`. It must build alone, so it holds a copy of the core made by `tools/sync-core.sh`; a test fails if the copies differ.
- `python/`: the Python package `geoseam`, described in [python-design.md](python-design.md).
- The rest of the repository is in [repository.md](repository.md).

## Core
One call: values, neighbour pairs, a price per pair, place weights, limits, k or a range, seed, and how long to search. Back: labels, cost, moves tried, or a reason for failure.
- **Search length** is an amount of work (`effort`; 1 = what 5 min(1, n / 500) + 5n / 1000 s give on an Apple M4 Pro, chosen as told below) or a time limit in seconds. With `effort`, the same seed gives the same answer on the same build, however busy the machine is. All internal shares of time become shares of work. `cores`, 2 by default, does not change the answer; what `effort = 1` takes today is in the README.
- **Prices may be negative** (seams stronger than 1). Everything that assumed otherwise is checked, contraction and "is this region worth merging" included.
- An interrupt callback, polled at least every 0.1 s or so. Two calls at once in one process must not touch each other.

## R, as a user meets it

```r
library(sf); library(dplyr); library(geoseam)
set.seed(1)

fit <- tracts |>
  geoseam(c(income, rent, starts_with("age")), k = 8,
          simplicity = 0.4, min_size = 20,
          seams = list(seam(county, strength = 2), seam(rivers_basin, strength = 1)))

augment(fit)                      # tracts, same class, order and columns, plus .region
tidy(fit)                         # sf, one row per region: size, share of variation, mean of each variable, geometry
glance(fit)                       # one row: k, variance explained, border complexity, sprawl, share along seams
augment(fit) |> ggplot() + geom_sf(aes(fill = .region))
augment(fit) |> group_by(.region) |> summarise(pop = sum(pop))   # geometry unions as usual

tracts |> mutate(region = geoseam_vec(pick(income, rent), geometry, k = 8))
tracts |> group_by(state) |> mutate(region = geoseam_vec(pick(income, rent), geometry, k = 5))
```

- **`geoseam(data, vars, k, ...)`**: `vars` is tidyselect; geometry is sticky and never a variable. Name, position, helpers and `all_of(chr)` all work. The data comes back untouched: class (tbl_sf, sf over data.frame, grouped), row order, row names, geometry column name, CRS, agr. A character vector kept in a variable works without tidyselect's warning; a column of the same name comes first. A data frame or data.table with one geometry column is taken as a map; without any it works when `nb` is given. A fit keeps its own copy of a data.table, which could otherwise be sorted in place afterwards.
- **`k`**: a number or `c(fewest, most)`.
- **`weight`**: a column by data masking (`weight = pop`) or its name in quotes (`"pop"`); the same for `nb` and the column of a `seam()`; `min_size`, `max_size` are then in its units, else in places.
- **Two measures of shape**, both in percent and reported for every fit. The owner's decision: they are different traits, with a name and an option each.
  - *Border complexity*, held down by `simplicity`: the share of all pairs of neighbours that a border between regions separates.
  - *Sprawl*, held down by `compactness`: the average squared distance of places from the middle of their region, in percent of what it is with one region.
  - The public text says these words, and does not speak of prices, costs or rewards. Inside the code a pair still has a price: what a border on it takes off the score.
- **`simplicity`**: default 0.4 (the owner's decision). `border = "count"` or `"length"`.
  - At 0.4 another 1% of neighbouring pairs is separated only if that explains at least 0.4 points more of the variation. At 0, borders wind round single places for a sliver of similarity.
  - It is a judgement and a starting point that gave readable maps in trials, not a derived or best value. The documentation says so, and `compare_options()` shows what it gives up, also when it was left at the default.
  - Both packages have this default. The core and the command line keep 0: they take prices, not opinions.
- **`compactness`**: default 0. One more percent of sprawl has to explain at least that many points more.
  - Not on by default: a ring of like suburbs may be a ring, and it can give up much similarity. On five maps 0.5 explained 1 to 4 points less, and values above 2 brought sprawl down little further.
  - Every place counts the same whatever its area. Weighing by area would need weighted sums of squares in the core.
  - Needs a geometry (in Python's `regions()` the argument `xy`). For longitude and latitude it is measured through the globe, so no projection is chosen for the user.
  - The core does not know about it: both packages pass the locations on as further variables (`design/algorithm.md`).
- **`seams`**: a `seam()` or a list of them. `seam(x, strength = 1, never_cross = FALSE, as = c("auto", "areas", "barrier"))`: `x` is evaluated with the data as a mask, so it is a column (`county`), a vector as long as the data, or an sf/sfc layer of polygons or lines. Layers are put in the data's CRS and cut to its extent.
  - **Areas** (polygons): each place goes to the polygon that covers most of it; say so when many places straddle a line. A border between two areas is on the seam. If more than half of the places given to polygons lie mostly outside them, the layer is probably a river: say so and name `as = "barrier"`.
  - **Barriers** (lines, such as rivers and roads): a pair of neighbours is on the seam when the straight segment between the two places' inner points (`st_point_on_surface`) crosses the layer at least once. Not an odd number of times: divided highways are often drawn as two parallel lines. There is no tolerance to set. An inner point exactly on the line counts to one side, the same for all points. With `as = "barrier"` polygons, such as wide rivers or lakes, use the same rule, and touching or crossing the polygon counts.
  - `"auto"` takes lines as barriers and polygons as areas. Lines and polygons mixed are an error unless `as` settles it; points are an error.
  - The same with s2 on and off for longitude/latitude data, or the documentation says where not.
  - Columns come first in the documentation. Rivers and roads are an advanced section that recommends `never_cross` and warns about thin regions from a high strength; nothing shows that following them makes regions better.
  - A border on a seam counts (1 - strength) times as much as an ordinary one; the strongest seam wins; strength may pass 1. Seams with `simplicity = 0` are an error that explains why.
  - `never_cross` removes the links. More separate pieces than k, or a piece below `min_size`, is an error that names the rows of the small pieces and says what to change.
  - `glance()` has a tibble in the list column `seam_pairs`: for each `seam`, how many `pairs` of neighbours it marked and how many of those are `used` as borders. `print()` gives the share used. Warn when a layer marks none, or most of them: a dense street network makes nearly every border a seam.
- **Neighbours** worked out from the polygons share an edge: their boundaries meet along a line, or the places overlap. `corners = FALSE` is the default (the owner's decision). With corners counted, regions on a real map held together at single points and looked like 10 to 16 pieces for 8 regions, and shared edges explained as much, within the spread between seeds. If a map is in pieces that touch at a corner, the error mentions `corners = TRUE`. Together with `nb` it is an error.
- **`nb`**: NULL (worked out from the polygons), an spdep `nb`, a list of integers, or a list column such as sfdep's (`nb = nb`).
- **Islands**: by default an error naming the rows; `islands = "link"` joins each separate piece to the nearest place and names the rows. Among equally near places it takes the first in the data.
  - With `never_cross`, that is the nearest place on the same side of every such seam, and pieces cut off only inside their own side are joined too (for instance where places were left out for missing values). For areas the same side is the same area. For barriers it is a link that does not cross them.
  - A link past a barrier must also stay on the map, places left out included; otherwise it runs round the end of the line outside the map and joins the two sides. Only pieces apart without the barrier, real islands, may be linked over open water.
  - A piece with no such place stays apart, and the message says so.
- **Missing values**: by default an error naming the columns and how many rows; `na = "omit"` leaves those places out and gives them `NA`.
- **`.region`** is a factor, so maps get a discrete scale; levels in order of first appearance.
- **Randomness**: `seed = NULL` draws from R's own generator, so `set.seed()` works; the core never touches R's state otherwise.
- **`geoseam_vec(x, geometry, k, ...)`** returns the factor alone, for `mutate()`, and works by group.
- **Results without the tidyverse:** `fit$region` is a promise, in the order of the rows. `plot`, `summary` (with the table `$regions`), `st_as_sf` and `as.data.frame` work on a fit.
- **`augment`, `tidy`, `glance`** come from `generics` and are re-exported, because a fit answers for places, regions and the whole map, as `kmeans` does in broom. The documentation says what each returns and does not lead with them. `print` exists. `dplyr` and `ggplot2` are only suggested.
- **`compare_options(fit)`**: reruns without each option in turn and gives a tibble of variance explained and what changed. Separate, because it costs more runs.
- **`stability(fit, noise = 0.25, times = 50)`**: draws the regions again with noise added to the data, matches the regions of each redraw to those of the fit by the places they share, and counts how often every border comes back and every place stays.
  - The solver and the data stay as they are; it only reports. `noise` is a share of each variable's spread, or the analyst's own standard errors. The default is a judgement.
  - The word is "stability", and the numbers are shares of redraws. They are not called confidence or probability, because they depend on the noise chosen.
  - It is the slowest thing in the package. A message gives the expected time beforehand when it is over half a minute, worked out from how long the fit took, and there is a progress display in both packages.
  - The noise comes from the core, so that the same seed gives the same shares in R and in Python.
  - The number of regions is kept at that of the fit. A redraw that finds no division within the limits is left out and counted in a message.

Imports: Rcpp, sf, rlang, tidyselect, generics, tibble, cli. All of them are already there for anyone using sf with the tidyverse. LinkingTo: Rcpp. Rcpp lives in one small file.

Not in this round: long data, sfnetworks, parallel runs, a website.

## Checks fixed before building
1. **Core against the tested build** (b39e088), same time budget, 28 maps from the project's trials, no border price and 0.1, two seeds: mean cost no more than 0.1 points worse overall, no map more than 0.5 worse on average. (These prices are not the 0.4 that is the default in the packages.) `effort = 1` meets the same bar.
2. Same seed and effort: identical labels ten times, also with the machine loaded and with two calls at once.
3. Small maps where every answer can be listed (n up to 12, with limits, positive and negative prices): the best one is found.
4. Every answer: connected, k right, limits kept, `never_cross` kept, the reported cost equal to one worked out separately.
5. `R CMD check --as-cran` clean without network; tests skip nothing silently.
6. The tidy contract above has a test for each line, including grouped data, renamed geometry columns, s2 on and off, and an sf that is not a tibble.
7. The line rule on a map of Philadelphia (2,743 pairs, 184 on a county line), with the county lines simplified and shifted: at least 95% of the true pairs found and at least 90% of the marked pairs right, at each of the three offsets.

## Search length on small maps: the rule, written before the results
`effort = 1` has been 5 + 5n / 1000 seconds of the reference machine, so never under 5 s. The fixed part is to shrink with the number of places: **5 min(1, n / 1000)^a + 5n / 1000**, with a larger `a` for less work. From 1,000 places on nothing changes.

- **Candidates:** a = 1/2, 1, 2, 4, against the present amount (a = 0).
- **Maps:** generated only, by `core/tests/effort.py`: irregular maps of 20, 50, 100, 200, 350, 500, 700 and 850 places, 16 at each size, k = 3, 8 and 20 (where k is at most half the places), border price 0 and 0.1.
- **Choice:** the largest `a` whose mean cost, over the maps, k and prices of a size, is at most 0.05 points above the present amount, at every size.
- **Two confirmations, each of which sends the choice back to the next smaller `a` if it fails:** the same bar on 16 fresh maps per size, and check 3 (every answer listed, up to 12 places) at `effort = 1`.
- Then check 1 again for `effort = 1`, with its original bar.

**Result of the first round: no candidate passes.** Mean cost above the present amount, in points (standard errors 0.02 to 0.04 from 200 places on):

| Places | a = 1/2 | 1 | 2 | 4 |
|--:|--:|--:|--:|--:|
| 20 | 0.000 | 0.019 | 0.000 | 0.000 |
| 50 | 0.000 | 0.007 | 0.008 | 0.006 |
| 100 | 0.019 | 0.025 | 0.060 | 0.074 |
| 200 | 0.030 | 0.050 | 0.074 | 0.097 |
| 350 | 0.054 | 0.064 | 0.105 | 0.175 |
| 500 | 0.038 | 0.035 | 0.096 | 0.143 |
| 700 | 0.015 | -0.006 | 0.069 | 0.040 |
| 850 | 0.008 | -0.008 | -0.021 | 0.040 |

Maps of 200 to 500 places need nearly all of the present work, and those below 100 very little of it. So a second round, also written before its results, with a fixed part that is full from fewer places on: **5 min(1, n / m) + 5n / 1000**.

- **Candidates:** m = 700, 500, 350, 200; a larger m is less work. From m places on nothing changes.
- **Maps:** the same kinds, sizes, k and prices, but fresh ones and 32 at each size, because the noise was as large as the bar.
- **Choice:** the largest m within the same 0.05 points at every size. If none passes, `effort = 1` stays as it is.
- **Confirmations:** the same two, the first on 32 more fresh maps; a failure sends the choice to the next smaller m.

**Result of the second round**, in points above the present amount (standard errors up to 0.03; a dash where nothing changes):

| Places | m = 700 | 500 | 350 | 200 | 700, confirmation | 500, confirmation |
|--:|--:|--:|--:|--:|--:|--:|
| 20 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 50 | 0.008 | 0.005 | 0.003 | 0.002 | 0.017 | 0.005 |
| 100 | 0.039 | 0.027 | 0.025 | 0.000 | -0.024 | -0.002 |
| 200 | 0.044 | 0.014 | 0.032 | - | 0.033 | 0.016 |
| 350 | 0.039 | 0.021 | - | - | 0.028 | 0.033 |
| 500 | 0.010 | - | - | - | 0.051 | - |

All four pass, so the choice was m = 700. Its confirmation fails at 500 places (0.0506 against 0.05), which by the rule leaves m = 500. That is confirmed, on the same maps, and check 3 finds the best answer on all 154 small maps at `effort = 1`.

**The rule: `effort = 1` is 5 min(1, n / 500) + 5n / 1000 seconds of the reference machine.** For 20 places that is 0.3 s of the 5.1 s before, for 100 1.5 of 5.5, for 200 3 of 6, for 350 5.25 of 6.75, and from 500 on the same.
