#' Say where borders should run
#'
#' A seam is a line on the map that region borders are drawn towards: the edges
#' of counties or of an earlier set of regions, or a map layer. Give one, or a
#' list of several, to the `seams` argument of [geoseam()].
#'
#' @details
#' `strength` sets how strongly borders follow the seam. At 0 the seam makes no
#' difference. At 1, the default, the search does not hold borders along it
#' against a division, and keeps only the other borders simple. (The border
#' complexity in [glance()] still counts them all.) Above 1 they count in a
#' division's favour: around 2 the seam is clearly preferred, and from about 4 it
#' can outweigh the data. Look then for thin strips along the seam whose places
#' have little in common. These steps are a rule of thumb
#' from one map. If no region may cross the seam, use `never_cross` and not a
#' high strength. Where several seams meet, the strongest one counts.
#'
#' How much border complexity counts at all is set by `simplicity` in
#' [geoseam()]. A preferred seam needs it to be above 0, and is an error
#' otherwise. `never_cross` works without.
#'
#' **Areas.** A column or a layer of polygons puts every place in one area, and
#' the border between two neighbours is on the seam when their areas differ.
#' A place goes to the polygon that covers the largest part of it, however
#' small, and places outside every polygon count as an area of their own.
#'
#' **Barriers.** For rivers and roads, think first about whether they must
#' divide the regions, and use `never_cross` if so. As a preference they only
#' move borders towards the line, and the regions usually explain a little less.
#' A layer of lines separates two neighbours when the straight
#' line between a point well inside one and a point well inside the other (see
#' [sf::st_point_on_surface()]) crosses the layer at least once. The layer does
#' not have to follow the borders of the places exactly. Where a
#' line runs through the middle of places, each of them counts to the side its
#' inner point is on. Many maps draw a wide river as a long, thin polygon that
#' covers the water. Like any polygon it is then read as an area, and the places
#' along both of its banks can be put in it together. Give it with
#' `as = "barrier"` to separate the two banks instead. A line that ends halfway separates only the places it
#' passes between. In a dense street
#' network nearly every pair of places is separated, which says nothing; keep
#' the main roads.
#'
#' **Seams that are never crossed** can leave places cut off from the rest of
#' their side, for instance where others were left out for missing values. Each
#' such piece needs a region of its own, unless `islands = "link"` in
#' [geoseam()] joins it to the nearest place on the same side. For a barrier
#' that is the nearest place a straight link reaches without crossing it or
#' leaving the map; only real islands are linked over open water.
#'
#' Layers are moved to the CRS of the data. For longitude and latitude, lines
#' are taken as straight between coordinates, whether or not
#' [sf::sf_use_s2()] is on, so the answer is the same either way. Layers that
#' cross the antimeridian are not handled.
#'
#' @param x Where the seam is. A column of the data (`county`, or in quotes `"county"`), a vector with a
#'   value for each place, or an sf or sfc layer of polygons or lines with a CRS,
#'   such as [sf::st_read()] gives. It is
#'   looked up in the data first, then where `seam()` is called.
#' @param strength How strongly borders follow the seam: 0 or more. See Details.
#' @param never_cross If `TRUE`, no region may lie on both sides of the seam.
#' @param as How to read a layer. `"auto"` takes polygons as areas and lines as
#'   barriers. `"barrier"` lets polygons, such as a wide river or lakes,
#'   separate the places on either side of them.
#'
#' @returns An object to pass to the `seams` argument of [geoseam()] or
#'   [geoseam_vec()].
#' @export
#' @examples
#' seam(county, strength = 2)
#'
#' library(sf)
#' nc <- st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE)
#' road <- st_sfc(st_linestring(rbind(c(-84, 35.4), c(-76, 35.9))), crs = st_crs(nc))
#'
#' fit <- geoseam(nc, c(BIR74, SID74), k = 5, simplicity = 0.4,
#'   seams = seam(road), effort = 0.1, seed = 1)
#' glance(fit)
seam <- function(x, strength = 1, never_cross = FALSE, as = c("auto", "areas", "barrier")) {
  call <- rlang::current_env()
  if (missing(x)) stop_geoseam("{.arg x} must say where the seam is.", "seam", call)
  structure(
    list(
      x = enquo(x),
      strength = check_number(strength, "strength", call, least = 0),
      never_cross = check_flag(never_cross, "never_cross", call),
      as = rlang::arg_match(as)
    ),
    class = "geoseam_seam"
  )
}

#' @export
print.geoseam_seam <- function(x, ...) {
  cat("<geoseam seam> ", rlang::as_label(x$x), if (x$never_cross) ", never crossed" else paste0(", strength ", format(x$strength)), "\n", sep = "")
  invisible(x)
}

# Each seam with its x worked out: `id`, an area for each place, or `layer`, a flat sfc of barriers.
evaluate_seams <- function(seams, mask, geometry, n, call) {
  if (inherits(seams, "geoseam_seam")) seams <- list(seams)
  if (length(seams) == 0L) return(list())
  if (!is.list(seams) || !all(vapply(seams, inherits, NA, what = "geoseam_seam"))) {
    stop_geoseam("{.arg seams} must be a {.fn seam}, or a list of them.", "seam", call)
  }
  values <- lapply(seams, function(s) rlang::eval_tidy(s$x, mask))
  named <- n != 1L & vapply(values, rlang::is_string, NA)
  labels <- vapply(seq_along(seams), function(j) if (named[j]) values[[j]] else rlang::as_label(seams[[j]]$x), "")
  values[named] <- lapply(values[named], function(column) {
    if (!column %in% names(mask)) {
      file <- grepl("[.](gpkg|shp|geojson|json|kml|fgb|gdb|parquet)$", column, ignore.case = TRUE)
      stop_geoseam(
        c(
          "Seam {.code {column}}: there is no such column in the data.",
          "i" = if (file) "To use a file, read it first: {.code seam(sf::st_read(\"{column}\"))}."
        ),
        "seam", call
      )
    }
    mask[[column]]
  })
  Map(function(s, x, label) {
    s$label <- label
    s$x <- NULL
    if (inherits(x, "sf")) x <- sf::st_geometry(x)
    if (inherits(x, "sfc")) {
      return(read_layer(s, x, geometry, call))
    }
    if (!is.atomic(x) || is.null(x) || !is.null(dim(x)) || length(x) != n) {
      stop_geoseam(
        c(
          "Seam {.code {label}} must be a column, a vector with a value for each of the {n} places, or an sf layer.",
          "x" = "It is {.obj_type_friendly {x}}{if (is.atomic(x)) paste(' of length', length(x))}.",
          "i" = if (inherits(x, "sfg")) {
            "Give it a CRS and make it a layer with {.code sf::st_sfc(x, crs = ...)}."
          } else if (is.data.frame(x) || inherits(x, c("Spatial", "SpatVector"))) {
            "If it has shapes, make it a layer with {.fn sf::st_as_sf}."
          }
        ),
        "seam", call
      )
    }
    if (s$as == "barrier") {
      stop_geoseam("Seam {.code {label}} is not a layer, so it cannot be a barrier.", "seam", call)
    }
    s$id <- as.vector(x)
    if (is.factor(x)) s$id <- as.character(x)
    s$from_layer <- FALSE
    s
  }, seams, values, make.unique(labels, sep = " "), USE.NAMES = FALSE)
}

read_layer <- function(s, layer, geometry, call) {
  label <- s$label
  if (is.null(geometry)) {
    stop_geoseam("Seam {.code {label}} is a layer, and the data has no geometry to lay it over.", "seam", call)
  }
  layer <- layer[!sf::st_is_empty(layer)]
  dims <- sf::st_dimension(layer)
  if (length(layer) == 0L) stop_geoseam("Seam {.code {label}} is an empty layer.", "seam", call)
  if (any(dims == 0L)) {
    stop_geoseam("Seam {.code {label}} has points in it; a seam needs lines or polygons.", "seam", call)
  }
  if (s$as == "auto" && length(unique(dims)) > 1L) {
    stop_geoseam(
      c(
        "Seam {.code {label}} mixes lines and polygons.",
        "i" = "Use {.code as = \"barrier\"} if both separate the places on either side of them, or split the layer."
      ),
      "seam", call
    )
  }
  if (s$as == "areas" && any(dims != 2L)) {
    stop_geoseam("Seam {.code {label}} has lines in it, and only polygons are areas.", "seam", call)
  }
  here <- sf::st_crs(geometry)
  there <- sf::st_crs(layer)
  if (is.na(here) != is.na(there)) {
    stop_geoseam(
      c(
        "Seam {.code {label}} and the data must both have a CRS, or neither.",
        "x" = if (is.na(there)) "The seam has none." else "The data has none.",
        "i" = "Say which CRS its coordinates are in with {.fn sf::st_set_crs}."
      ),
      "seam", call
    )
  }
  if (!is.na(here) && here != there) layer <- sf::st_transform(layer, here)
  layer <- flat(layer)
  s$from_layer <- TRUE
  if (s$as == "barrier" || (s$as == "auto" && all(dims == 1L))) {
    s$layer <- layer
  } else {
    s$id <- covering_area(flat(geometry), layer, label, call)
  }
  s
}

# For each place the polygon of the layer that covers most of it, or 0 where there is none.
covering_area <- function(places, layer, label, call) {
  known <- !sf::st_is_empty(places)
  id <- integer(length(places))
  flat_places <- sf::st_dimension(places) %in% 2L
  if (!all(flat_places | !known)) places[known] <- sf::st_point_on_surface(places[known])
  inside <- sf::st_covered_by(places, layer)
  one <- known & lengths(inside) == 1L
  id[one] <- unlist(inside[one])
  rest <- which(known & !one)
  if (length(rest) == 0L) return(id)
  if (!all(flat_places | !known)) {
    first <- vapply(inside[rest], function(v) if (length(v)) v[1] else 0L, 0L)
    id[rest] <- first
  } else {
    overlap <- tryCatch(
      suppressWarnings(sf::st_intersection(places[rest], layer)),
      error = function(e) {
        stop_geoseam(c("Seam {.code {label}} could not be laid over the places.", "i" = "Try {.fn sf::st_make_valid} on both."), "seam", call, parent = e)
      }
    )
    idx <- attr(overlap, "idx")
    area <- as.double(sf::st_area(overlap))
    o <- order(idx[, 1], -area)
    o <- o[area[o] > 0]
    o <- o[!duplicated(idx[o, 1])]
    id[rest[idx[o, 1]]] <- idx[o, 2]
    share <- area[o] / as.double(sf::st_area(places[rest[idx[o, 1]]]))
    split <- sum(share < 0.9)
    given <- sum(id > 0L)
    mostly_outside <- sum(share < 0.5)
    if (mostly_outside > given / 2) {
      cli::cli_inform(
        c(
          "!" = "Seam {.code {label}}: {mostly_outside} of the {given} places given to its polygons lie mostly outside them.",
          "i" = "For a river or lakes that should separate the places on either side, use {.code as = \"barrier\"}."
        ),
        class = "geoseam_message_barrier"
      )
    } else if (split > 0.1 * length(places)) {
      cli::cli_inform(
        c("!" = "Seam {.code {label}}: {split} of {length(places)} places have more than a tenth of their area outside the polygon they were given to."),
        class = "geoseam_message_straddle"
      )
    }
  }
  outside <- sum(id == 0L & known)
  if (outside > 0L && outside < length(places)) {
    cli::cli_inform(
      c("i" = "Seam {.code {label}}: {outside} place{?s} {?lies/lie} in none of its polygons, and count as an area of their own."),
      class = "geoseam_message_outside"
    )
  }
  id
}

# Which pairs of neighbours each seam separates: a logical matrix, one row per pair, one column per seam.
mark_pairs <- function(seams, pairs, geometry, call) {
  count <- length(pairs$from)
  ways <- NULL
  marks <- vapply(seams, function(s) {
    if (!is.null(s$id)) return(s$id[pairs$from] != s$id[pairs$to])
    if (is.null(ways)) ways <<- segments_between(pairs, inner_points(geometry, call))
    crossed(ways, s$layer)
  }, logical(count))
  matrix(marks, nrow = count, ncol = length(seams), dimnames = list(NULL, vapply(seams, function(s) s$label, "")))
}

# A layer that separates nothing, or nearly everything, is probably not the one that was meant. Nor is a column
# with a value of its own for each place, such as an identifier.
warn_seams <- function(seams, marks, busy) {
  count <- nrow(marks)
  for (j in seq_along(seams)) {
    label <- colnames(marks)[j]
    hit <- sum(marks[, j])
    if (!seams[[j]]$from_layer) {
      if (count > 1L && hit == count && !anyDuplicated(seams[[j]]$id)) {
        cli::cli_warn(
          c("Seam {.code {label}} has a different value for every place, so it guides nothing.", "i" = "It should name larger areas, such as the county of each place."),
          class = "geoseam_warning_seam"
        )
      }
      next
    }
    if (hit == 0L && count > 0L && !busy[j]) {
      cli::cli_warn("Seam {.code {label}} separates no neighbouring places, so it changes nothing.", class = "geoseam_warning_seam")
    } else if (hit > count / 2) {
      cli::cli_warn(
        c("Seam {.code {label}} separates {hit} of the {count} pairs of neighbours.", "i" = "A seam that is nearly everywhere guides nothing; keep only the main lines."),
        class = "geoseam_warning_seam"
      )
    }
  }
}

# A point well inside each place. All move together by a millionth of the map's size, askew. On a
# regular grid a line can run exactly through the inner points; this way each of them is on one side
# of it, and the same side.
inner_points <- function(geometry, call) {
  shape <- flat(geometry)
  if (any(sf::st_is_empty(shape))) {
    stop_geoseam("A layer cannot be laid between places with an empty geometry.", "seam", call)
  }
  at <- sf::st_coordinates(suppressWarnings(sf::st_point_on_surface(shape)))
  box <- sf::st_bbox(shape)
  hair <- 1e-6 * max(box[["xmax"]] - box[["xmin"]], box[["ymax"]] - box[["ymin"]])
  unname(cbind(at[, 1] + 0.83 * hair, at[, 2] + 0.55 * hair))
}

segments_between <- function(pairs, points) {
  ends <- cbind(points[pairs$from, , drop = FALSE], points[pairs$to, , drop = FALSE])
  sf::st_sfc(lapply(seq_len(nrow(ends)), function(i) sf::st_linestring(matrix(ends[i, ], 2, byrow = TRUE))))
}

crossed <- function(ways, layer) {
  if (length(ways) == 0L) return(logical())
  layer <- layer[lengths(sf::st_intersects(layer, sf::st_as_sfc(sf::st_bbox(ways)))) > 0L]
  # The layer comes first because sf builds its index on the first argument, and a river has the most corners.
  seq_along(ways) %in% unlist(sf::st_intersects(layer, ways))
}
