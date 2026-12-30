# geoseam 0.5.1

* Two datasets, `philadelphia` and `schuylkill`: the 998 census tracts around Philadelphia with estimates and margins of error, and the river that runs through them.
* Six vignettes: a start, shape and size, seams, stability, difficult data, and the method.
* The solver was measured again on the 18 maps of its first test, and has kept its lead: see `vignette("method")`.
* The regions are the same as in 0.5.0.

# geoseam 0.5.0

* `stability()` shows how settled each border and each place is: it draws the regions again many times with noise added to the data, and counts how often every border comes back and every place stays in its region. `augment()` also gives the region a place could as well be in, `tidy()` the borders as lines, and `plot()` a map of either. It says beforehand how long it will take, and shows a progress bar.
* The regions are the same as in 0.4.1.

# geoseam 0.4.1

* A message names regions of a single place or below a tenth of the average size, when no `min_size` was given. `min_size = 0` allows them without the message. The regions themselves are the same as in 0.4.0.

# geoseam 0.4.0

* The search can use several processor cores: `cores`, 2 by default, or `options(geoseam.cores = )` for the whole session. The regions do not depend on it. With the two changes for speed, 1,000 places take about 3 seconds instead of 10.
* The same seed gives other regions than in 0.3.0, because the search is planned differently.
* `geoseam_vec()` no longer asks for `geometry` when `nb` is given.

# geoseam 0.3.0

* First version as a package. It replaces the script `r/geoseam.R`, which needed the solver built by hand.
* `geoseam()` divides an sf object or a data frame into connected regions, with limits on size, a price on borders, and seams that borders are drawn towards. Its results are read with `augment()`, `tidy()` and `glance()`.
* `geoseam_vec()` returns the regions as a factor, for `mutate()`, also within groups.
* Places are neighbours when they share an edge. `corners = TRUE` also counts those that touch only at a corner.
* `seam()` takes columns, polygons and lines, and says so when a river drawn as a polygon was probably meant as a barrier.
* `compare_options()` shows what each option costs.
* Borders have a price by default, `compactness = 0.4`: a starting point for readable maps, not a derived or best value. `compactness = 0` looks only at how alike places are.
* `islands = "link"` joins separate pieces to the nearest place, also those that a seam with `never_cross = TRUE` and missing neighbours cut off inside their own side.
* `glance()` tells for each seam how many pairs of neighbours it separates, and how many of those are used as borders.
* Maps of fewer than 500 places are searched for less time: 1 to 2 seconds for 100 places with `effort = 1`.
