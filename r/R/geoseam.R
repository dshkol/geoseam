#' Divide a map into connected regions of similar places
#'
#' `geoseam()` groups the rows of an sf object, such as counties or census
#' tracts, into `k` connected regions that are as alike inside as possible on
#' the variables you choose. `fit$region` is the region of each row,
#' [plot()] draws the map, and [summary()] describes the regions. `augment()`,
#' `tidy()` and `glance()` return the results as tables.
#'
#' @details
#' Regions are judged on three things, each in percent:
#' * **Variance explained:** how alike the places in a region are. It is 0 for a
#'   single region and 100 if all places within each region are the same.
#' * **Border complexity:** the share of all pairs of neighbours that a border
#'   between regions separates. A border that winds separates more pairs than a
#'   straight one.
#' * **Sprawl:** how far places lie from the middle of their region. It is the
#'   average squared distance, in percent of what it is with the whole map as
#'   one region.
#'
#' The search looks for the division with the highest variance explained, minus
#' `simplicity` times border complexity, minus `compactness` times sprawl. A
#' [seam()] changes how much the borders along it count.
#' Complexity goes up and sprawl goes down with the number of regions, so
#' compare them only between maps with the same number.
#'
#' **Simple borders.** Asked only for places that are alike, the search winds
#' borders around single places to gain a sliver of similarity. `simplicity`
#' sets how strongly it avoids that. At the default of 0.4, separating another
#' one percent of all pairs of neighbours has to explain at least 0.4 points
#' more of the variation. At 0 border complexity does not count, and higher
#' values give simpler borders. The default of 0.4 worked well in development
#' testing but is somewhat arbitrary and your mileage may vary.
#'
#' **Compact regions.** A region can have simple borders and still be long, or
#' wrap around others. `compactness` draws the places of a region together. At
#' 1, another percentage point of sprawl has to explain at least one point more of the
#' variation. It is 0 by default, because it can cost a lot of similarity, and
#' because a ring of like suburbs may really be a ring. Every place counts the
#' same, whatever its area, and large regions count for more than small ones, so
#' it also favours regions of similar extent.
#'
#' Try a few values and look at the maps; [compare_options()] shows how much
#' variance explained each option gives up.
#'
#' **Which division you get.** The search is random, and longer searches find
#' slightly better answers. It stops after a fixed amount of work, so the same
#' seed and `effort` give the same regions on the same installation, however
#' busy the computer is. With `seconds` it stops by the clock instead, and
#' answers can vary. With `effort = 1` and two cores a whole call takes 0.5 seconds
#' for 100 places, 2.2 for 500, 3.1 for 1,000 and 6.9 for 3,000: medians measured
#' with the bench package on an Apple M4 Pro, by
#' [this script](https://github.com/dshkol/geoseam/tree/main/study/speed). Lower
#' `effort` while exploring.
#'
#' **A caution.** Data without any regions in it are divided just as readily. A high share of variance explained does not show that the
#' regions are real.
#'
#' Neighbours are places whose polygons share an edge (rook contiguity). With
#' `queen = TRUE`, touching at a point is enough (queen contiguity). For longitude and latitude this is judged on
#' the coordinates as they stand, so the answer does not depend on
#' [sf::sf_use_s2()], and places are not joined across the antimeridian. Give
#' `nb` for anything else.
#'
#' @param data An sf object with one row per place. Or a data frame or
#'   data.table with one geometry column, or with none if `nb` is given. Groups are ignored; see [geoseam_vec()] for regions within groups.
#' @param vars <[`tidy-select`][tidyselect::language]> The variables to compare
#'   places on: `c(income, rent)`, or a character vector such as
#'   `c("income", "rent")`. They must be numeric. Geometry is never one of them.
#' @param k The number of regions, or `c(fewest, most)`.
#' @param ... Not used; the arguments that follow must be named.
#' @param weight <[`data-masking`][rlang::args_data_masking]> A column such as
#'   population, with or without quotes, in whose units `min_size` and `max_size` are given. Without
#'   it they count places. It has no part in the comparison of places.
#' @param min_size,max_size The least and most a region may hold: places, or with
#'   a `weight` the units of that column, such as people. Without a `min_size`
#'   a message names regions below a tenth of the average size, and without a
#'   `weight` also single places if the average is four or more. Any `min_size`,
#'   also 0, turns it off.
#' @param simplicity How strongly to keep borders simple: 0 or more. One more
#'   percentage point of border complexity has to explain at least this many more points
#'   of the variation. The default of 0.4 is a starting point. See Details.
#' @param compactness How strongly to keep regions compact: 0, the default, or
#'   more. One more percentage point of sprawl has to explain at least this many more
#'   points of the variation. Needs the geometry of the places. See Details.
#' @param border What border complexity counts: `"count"` every pair of
#'   neighbours alike, `"length"` in proportion to the border they share.
#' @param seams Where borders should preferably run: a [seam()] or a list of
#'   them. Does not work with `simplicity = 0`, unless the seam is never crossed.
#' @param nb <[`data-masking`][rlang::args_data_masking]> The neighbours of
#'   each place, if not those worked out from the polygons: an spdep `nb`
#'   object, a list of row numbers, or a list column such as sfdep makes.
#' @param queen Which places are neighbours: by default those that share an edge
#'   (rook contiguity), and with `TRUE` also those that touch only at a point
#'   (queen contiguity). A region can then hang together at a single point.
#' @param islands What to do when the map is in separate pieces: stop and name
#'   the rows, or `"link"` each piece to the nearest place. With a seam that is
#'   never crossed, a piece is linked to the nearest place on its own side, also
#'   when it is cut off only there. A message names the rows.
#' @param na What to do about missing values: stop, or `"omit"` those places
#'   and give them the region `NA`.
#' @param standardize Give every variable the same spread first?
#' @param effort How much work to put into the search. See Details.
#' @param seconds Search for this long instead.
#' @param seed A whole number that decides the random choices. By default it is
#'   drawn from R's generator, so [set.seed()] works.
#' @param cores The number of processor cores to use. With `effort` it changes
#'   how long the search takes and not the regions. `options(geoseam.cores = 4)`
#'   sets it for the whole session.
#'
#' @returns A `geoseam` object. `fit$region` is a factor with the region of each
#'   row of the data, in the same order, `NA` for places left out. The object is
#'   read with [summary()], [plot()], `st_as_sf()`, `as.data.frame()`, `augment()`,
#'   `tidy()` and `glance()`, see [geoseam-methods], and goes into
#'   [compare_options()] and [stability()].
#' @seealso [seam()] for borders along counties and other existing lines.
#' @export
#' @examples
#' library(sf)
#' nc <- st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE)
#' nc$sids <- 1000 * nc$SID74 / nc$BIR74
#' nc$nonwhite <- nc$NWBIR74 / nc$BIR74
#'
#' fit <- geoseam(nc, c("sids", "nonwhite"), k = 6, simplicity = 0.3, effort = 0.1, seed = 1)
#' fit
#' plot(fit)
#' nc$region <- fit$region
#'
#' # the same in a pipe
#' nc |>
#'   geoseam(c(sids, nonwhite), k = 6, simplicity = 0.3, effort = 0.1, seed = 1) |>
#'   tidy()
#'
#' # between 4 and 8 regions with at least 20,000 births each
#' nc |>
#'   geoseam(c(sids, nonwhite), k = c(4, 8), weight = BIR74, min_size = 20000,
#'     effort = 0.1, seed = 1) |>
#'   glance()
geoseam <- function(data, vars, k, ..., weight = NULL, min_size = NULL, max_size = NULL, simplicity = 0.4, compactness = 0,
                    border = c("count", "length"), seams = NULL, nb = NULL, queen = FALSE, islands = c("error", "link"),
                    na = c("error", "omit"), standardize = TRUE, effort = 1, seconds = NULL, seed = NULL,
                    cores = getOption("geoseam.cores", 2)) {
  call <- rlang::current_env()
  rlang::check_dots_empty()
  if (!is.data.frame(data)) {
    stop_geoseam(
      c(
        "{.arg data} must be an sf object or a data frame, not {.obj_type_friendly {data}}.",
        "i" = if (inherits(data, c("Spatial", "SpatVector"))) "Convert it with {.fn sf::st_as_sf}."
      ),
      "input", call
    )
  }
  rlang::check_required(vars)
  rlang::check_required(k)
  if (nrow(data) == 0L) stop_geoseam("{.arg data} has no rows.", "input", call)
  if (".region" %in% names(data)) {
    stop_geoseam(
      c("{.arg data} already has a column {.field .region}, where the new regions go.", "i" = "Rename it to keep it, or drop it."),
      "input", call
    )
  }
  geometry <- geometry_of(data)
  mask <- as.list(data)
  if (is.null(geometry) && rlang::quo_is_null(enquo(nb)) && sum(vapply(mask, inherits, NA, what = "sfc")) > 1L) {
    stop_geoseam(c("{.arg data} has more than one geometry column.", "i" = "Say which one to use with {.code sf::st_as_sf(data, sf_column_name = )}."), "input", call)
  }
  at <- select_columns(enquo(vars), mask, nrow(data), call)
  x <- as_values(rlang::set_names(mask[at], names(at)), call)
  problem <- new_problem(
    x = x, geometry = geometry, k = k, weight = named_column(rlang::eval_tidy(enquo(weight), mask), mask, "weight", call), min_size = min_size,
    max_size = max_size, simplicity = simplicity, compactness = compactness, border = rlang::arg_match(border),
    seams = evaluate_seams(seams, mask, geometry, nrow(data), call), nb = named_column(rlang::eval_tidy(enquo(nb), mask), mask, "nb", call),
    queen = queen, islands = rlang::arg_match(islands), na = rlang::arg_match(na), standardize = standardize,
    effort = effort, seconds = seconds, seed = seed,
    cores = cores, call = call
  )
  start <- proc.time()[["elapsed"]]
  result <- solve_problem(problem, call)
  took <- proc.time()[["elapsed"]] - start
  tell_small(result, problem)
  structure(
    list(data = own_copy(data), region = region_factor(result, problem), result = result, problem = problem, took = took),
    class = "geoseam"
  )
}

#' Regions as a column
#'
#' The same as [geoseam()], but it takes columns and returns the regions as a
#' factor, for `dplyr::mutate()`, for `:=` in a data.table, or for `$<-`. By group it
#' makes regions within each group.
#'
#' @details
#' Each group is a search of its own, so the time depends on the size of the
#' groups: with `effort = 1` and two cores, under a second for one of 100 places
#' and about 2 for one of 350. Lower `effort` when there are many.
#'
#' `weight`, `nb` and the columns named in [seam()] are found in the data as
#' anywhere in `mutate()`. In grouped data `nb` would have to count rows within
#' the group.
#'
#' @param x The variables: a data frame, such as `dplyr::pick()` returns, a
#'   matrix or one numeric vector. Geometry columns are left out.
#' @param geometry The geometry column. Not needed if `nb` is given.
#' @param weight A number for each place, such as its population.
#' @param nb The neighbours of each place, if not those worked out from the
#'   polygons.
#' @inheritParams geoseam
#'
#' @returns A factor with a region for each place, with levels `"1"` to `k` in
#'   order of first appearance.
#' @export
#' @examples
#' library(sf)
#' nc <- st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE)
#' nc$region <- geoseam_vec(nc[c("BIR74", "SID74")], nc$geometry, k = 5, effort = 0.1)
#'
#' @examplesIf requireNamespace("dplyr", quietly = TRUE)
#' library(dplyr, warn.conflicts = FALSE)
#' nc |>
#'   mutate(region = geoseam_vec(pick(BIR74, SID74), geometry, k = 5, effort = 0.1)) |>
#'   group_by(region) |>
#'   summarise(births = sum(BIR74))
geoseam_vec <- function(x, geometry = NULL, k, ..., weight = NULL, min_size = NULL, max_size = NULL, simplicity = 0.4, compactness = 0,
                        border = c("count", "length"), seams = NULL, nb = NULL, queen = FALSE, islands = c("error", "link"),
                        na = c("error", "omit"), standardize = TRUE, effort = 1, seconds = NULL, seed = NULL,
                        cores = getOption("geoseam.cores", 2)) {
  call <- rlang::current_env()
  rlang::check_dots_empty()
  rlang::check_required(x)
  rlang::check_required(k)
  mask <- if (is.data.frame(x)) as.list(x) else list()
  x <- as_values(x, call)
  if (nrow(x) == 0L) return(factor(character()))
  if (inherits(geometry, "sf")) geometry <- sf::st_geometry(geometry)
  if (inherits(geometry, "sfc")) geometry <- sf::st_sfc(geometry, recompute_bbox = TRUE)
  if (!is.null(geometry) && !inherits(geometry, "sfc")) {
    stop_geoseam("{.arg geometry} must be a geometry column, not {.obj_type_friendly {geometry}}.", "input", call)
  }
  if (!is.null(geometry) && length(geometry) != nrow(x)) {
    stop_geoseam("{.arg geometry} has {length(geometry)} place{?s} and {.arg x} has {nrow(x)}.", "input", call)
  }
  problem <- new_problem(
    x = x, geometry = geometry, k = k, weight = weight, min_size = min_size, max_size = max_size,
    simplicity = simplicity, compactness = compactness, border = rlang::arg_match(border),
    seams = evaluate_seams(seams, mask, geometry, nrow(x), call), nb = nb, queen = queen,
    islands = rlang::arg_match(islands), na = rlang::arg_match(na), standardize = standardize, effort = effort, seconds = seconds, seed = seed,
    cores = cores, call = call
  )
  result <- solve_problem(problem, call)
  tell_small(result, problem)
  region_factor(result, problem)
}
