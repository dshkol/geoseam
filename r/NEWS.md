# geoseam 0.3.0

* First version as a package. It replaces the script `r/geoseam.R`, which needed the solver built by hand.
* `geoseam()` divides an sf object or a data frame into connected regions, with limits on size, a price on borders, and seams that borders are drawn towards. Its results are read with `augment()`, `tidy()` and `glance()`.
* `geoseam_vec()` returns the regions as a factor, for `mutate()`, also within groups.
* `seam()` takes columns, polygons and lines such as rivers and roads.
* `compare_options()` shows what each option costs.
