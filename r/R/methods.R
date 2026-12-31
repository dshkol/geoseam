#' Get results out of a fit
#'
#' @description
#' * `fit$region` is a factor with the region of each row of the data.
#' * `plot()` draws the map, and `summary()` prints the fit and its regions;
#'   `summary(fit)$regions` is the table of regions, without outlines.
#' * `st_as_sf()` returns the data as an sf object, and `as.data.frame()` as a
#'   data frame, with the region of each place in a new column, `.region`.
#'
#' The same for those who know the broom package:
#' * `augment()` returns the data as it was given, and `.region`.
#' * `tidy()` returns one row per region.
#' * `glance()` returns one row for the whole fit.
#'
#' @param x,object A fit from [geoseam()].
#' @param ... Not used. For `plot()`, passed on to the sf method.
#' @param row.names,optional Not used.
#'
#' @returns
#' `augment()`: the data with its class, groups, row order and columns
#' unchanged, and `.region`, a factor, at the end.
#'
#' `tidy()`: a tibble, or an sf object if the data has a geometry, with a row for each
#' region and columns
#' * `.region`, the region.
#' * `.places`, how many places it has.
#' * `.size`, the sum of `weight` in it, or the number of places again.
#' * `.variation`, the variation left inside it, in percent of all variation.
#'   Together with the variance explained these add up to 100.
#' * the mean of each variable, in its own units.
#' * the outline of the region.
#'
#' `glance()`: a tibble with one row and columns
#' * `k`, the number of regions.
#' * `variance_explained`, in percent.
#' * `border_complexity`, the percent of all pairs of neighbours that a border
#'   between regions separates, by count or by length as chosen in `border`.
#' * `sprawl`, how far places lie from the middle of their region, in percent of
#'   what it is with the whole map as one region. `NA` without a geometry.
#' * `along_seams`, the percent of the borders between regions that lie on a
#'   seam.
#' * `seam_pairs`, a list column with a tibble that has a row for each `seam`: how
#'   many `pairs` of neighbours it separates, and how many of those are `used`
#'   as borders between regions. `tidyr::unnest(glance(fit), seam_pairs)` gives
#'   them as columns.
#'
#' @name geoseam-methods
#' @examples
#' library(sf)
#' nc <- st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE)
#' fit <- geoseam(nc, c(BIR74, SID74), k = 4, effort = 0.1, seed = 1)
#' plot(fit)
#' table(fit$region)
#' summary(fit)
#'
#' map <- st_as_sf(fit)
#' map[1:3, c("NAME", ".region")]
#'
#' tidy(fit)
#' glance(fit)
NULL

#' @rdname geoseam-methods
#' @export
augment.geoseam <- function(x, ...) {
  with_columns(x$data, list(.region = x$region))
}

#' @rdname geoseam-methods
#' @exportS3Method sf::st_as_sf
st_as_sf.geoseam <- function(x, ...) as_map(augment(x), rlang::current_env())

#' @rdname geoseam-methods
#' @export
as.data.frame.geoseam <- function(x, row.names = NULL, optional = FALSE, ...) as.data.frame(augment(x))

as_map <- function(data, call) {
  if (inherits(data, "sf")) return(data)
  column <- geometry_name(data)
  if (is.null(column)) stop_geoseam("The data has no geometry, so it cannot become an sf object.", "input", call)
  if (inherits(data, "data.table")) data <- as.data.frame(data) # `[` of sf and of data.table do not go together
  sf::st_as_sf(data, sf_column_name = column)
}

# Through the attributes and not `$<-`, whose methods may rebuild or reorder what they are given.
with_columns <- function(data, columns) {
  if (is_dt(data)) {
    out <- own_copy(data)
    data.table::set(out, j = names(columns), value = unname(columns))
    return(out)
  }
  kept <- attributes(data)
  out <- c(as.list(data), columns)
  kept$names <- names(out)
  if (!is.null(kept$agr)) {
    known <- c(names(kept$agr), names(columns))
    kept$agr <- rlang::set_names(factor(c(as.character(kept$agr), rep(NA, length(columns))), levels = levels(kept$agr)), known)
  }
  attributes(out) <- kept
  out
}

#' @rdname geoseam-methods
#' @export
tidy.geoseam <- function(x, ...) {
  problem <- x$problem
  labels <- x$result$labels
  places <- tabulate(labels, x$result$k)
  by_region <- function(v) unname(rowsum(v, labels, reorder = TRUE))
  means <- by_region(problem$x) / places
  colnames(means) <- colnames(problem$x)
  out <- tibble::new_tibble(
    c(
      list(
        .region = factor(seq_len(x$result$k), levels = levels(x$region)),
        .places = places,
        .size = if (is.null(problem$weight)) as.double(places) else as.double(by_region(problem$weight)),
        .variation = left_inside(scaled_values(problem$x, problem$standardize), labels, x$result$k)
      ),
      lapply(seq_len(ncol(means)), function(j) means[, j]) |> rlang::set_names(colnames(means))
    ),
    nrow = x$result$k
  )
  shapes <- geometry_of(x$data)[problem$used]
  if (is.null(shapes)) return(out)
  column <- geometry_name(x$data)
  out[[column]] <- do.call(c, lapply(split(seq_along(labels), labels), function(i) sf::st_union(shapes[i])) |> unname())
  sf::st_as_sf(out, sf_column_name = column)
}

#' @rdname geoseam-methods
#' @export
glance.geoseam <- function(x, ...) {
  tibble::tibble(
    k = x$result$k,
    variance_explained = x$result$variance_explained,
    border_complexity = x$result$border_complexity,
    sprawl = x$result$sprawl,
    along_seams = x$result$along_seams,
    seam_pairs = list(seam_pairs(x))
  )
}

#' @rdname geoseam-methods
#' @export
print.geoseam <- function(x, ...) {
  p <- x$problem
  r <- x$result
  line <- function(...) cat(..., "\n", sep = "")
  line("<geoseam> ", r$k, " regions from ", plain(length(p$used)), " places")
  line("Variables: ", paste(colnames(p$x), collapse = ", "))
  line("Variance explained: ", percent(r$variance_explained))
  line("Border complexity: ", percent(r$border_complexity), if (!is.na(r$along_seams)) paste0(", with ", percent(r$along_seams), " of the borders along seams"))
  if (!is.na(r$sprawl)) line("Sprawl: ", percent(r$sprawl), " of the whole map's")
  on <- seam_pairs(x)
  for (j in seq_len(nrow(on))) {
    line(
      "Seam ", on$seam[j], ": ", if (p$never_cross[j]) "never crossed" else paste("strength", format(p$strength[j])),
      ", between ", plain(on$pairs[j]), " of ", plain(nrow(p$marks)), " pairs of neighbours",
      if (on$pairs[j] > 0L) paste0(", ", percent(100 * on$used[j] / on$pairs[j]), " of them separated")
    )
  }
  if (!is.null(p$min_size) || !is.null(p$max_size)) {
    size <- range(tidy_sizes(x))
    line("Region sizes: ", format(size[1], big.mark = ","), " to ", format(size[2], big.mark = ","), if (is.null(p$weight)) " places" else " in weight")
  }
  if (length(p$used) < p$places) line("Left out for missing values: ", p$places - length(p$used), " places")
  line("Search: ", if (is.null(p$seconds)) paste("effort", format(p$effort)) else paste(format(p$seconds), "seconds"), ", seed ", format(p$seed, scientific = FALSE))
  invisible(x)
}

percent <- function(v) if (is.na(v)) "not defined" else paste0(format(round(v, 1), nsmall = 1), "%")

tidy_sizes <- function(x) {
  weight <- x$problem$weight %||% rep(1, length(x$result$labels))
  as.double(rowsum(weight, x$result$labels))
}

#' @rdname geoseam-methods
#' @export
summary.geoseam <- function(object, ...) {
  regions <- tidy(object)
  if (inherits(regions, "sf")) regions <- sf::st_drop_geometry(regions)
  structure(list(fit = object, regions = regions), class = "summary.geoseam")
}

#' @export
print.summary.geoseam <- function(x, ...) {
  print(x$fit)
  cat("\n")
  print(x$regions, ...)
  invisible(x)
}

#' @rdname geoseam-methods
#' @export
plot.geoseam <- function(x, ...) {
  geometry <- geometry_of(x$data)
  if (is.null(geometry)) {
    stop_geoseam("There is nothing to draw: the data has no geometry.", "input", rlang::current_env())
  }
  shapes <- sf::st_sf(region = x$region, geometry = geometry)
  plot(shapes["region"], ...)
  invisible(x)
}

seam_pairs <- function(x) {
  marks <- x$problem$marks
  pairs <- x$problem$pairs
  cut <- x$result$labels[pairs$from] != x$result$labels[pairs$to]
  tibble::tibble(seam = as.character(colnames(marks)), pairs = as.integer(colSums(marks)), used = as.integer(colSums(marks & cut)))
}
