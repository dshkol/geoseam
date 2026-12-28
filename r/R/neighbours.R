# Which places are neighbours. Pairs are a list of two integer vectors, `from` < `to`, each pair once.
#
# All topology is worked out on the coordinates as they stand, with the CRS taken off. Shared borders
# have the same coordinates on both sides, so nothing is lost for longitude and latitude, and the
# answer does not depend on sf_use_s2(). The cost: borders that meet only across the antimeridian are
# not seen.

flat <- function(geometry) {
  geometry <- sf::st_zm(geometry)
  sf::st_crs(geometry) <- NA
  geometry
}

is_longlat <- function(geometry) isTRUE(sf::st_is_longlat(geometry))

new_pairs <- function(from, to, n) {
  low <- pmin(from, to)
  high <- pmax(from, to)
  key <- (as.double(low) - 1) * n + high
  keep <- which(low != high & !duplicated(key))
  keep <- keep[order(key[keep])]
  list(from = as.integer(low[keep]), to = as.integer(high[keep]))
}

pick_pairs <- function(pairs, keep) list(from = pairs$from[keep], to = pairs$to[keep])

pairs_from_polygons <- function(geometry, call) {
  dims <- sf::st_dimension(geometry)
  if (!all(is.na(dims) | dims == 2L)) {
    stop_geoseam(
      c(
        "Neighbours can only be worked out from polygons.",
        "i" = "Give them in {.arg nb}, for instance from {.fn spdep::knn2nb} or {.fn sfdep::st_knn}."
      ),
      "nb", call
    )
  }
  touching <- sf::st_intersects(flat(geometry))
  new_pairs(rep(seq_along(touching), lengths(touching)), unlist(touching), length(geometry))
}

pairs_from_nb <- function(nb, n, call) {
  hint <- c("i" = "{.arg nb} takes an {.pkg spdep} {.cls nb} object, a list of row numbers, or a list column made by {.pkg sfdep}.")
  if (inherits(nb, "listw")) nb <- nb$neighbours
  if (!is.list(nb) || is.data.frame(nb)) {
    stop_geoseam(c("{.arg nb} must be a list with the neighbours of each place, not {.obj_type_friendly {nb}}.", hint), "nb", call)
  }
  if (length(nb) != n) {
    stop_geoseam("{.arg nb} has neighbours for {length(nb)} place{?s}, and there are {n}.", "nb", call)
  }
  good <- vapply(nb, function(v) length(v) == 0L || (is.numeric(v) && all(is.finite(v)) && all(v == round(v) & v >= 0 & v <= n)), NA)
  if (!all(good)) {
    stop_geoseam(c("{.arg nb} must hold row numbers from 1 to {n}.", "x" = "Look at {rows_text(which(!good))}.", hint), "nb", call)
  }
  from <- rep(seq_len(n), lengths(nb))
  to <- as.integer(unlist(nb))
  keep <- to > 0L # spdep writes 0 for "none"
  new_pairs(from[keep], to[keep], n)
}

pieces <- function(n, pairs) pieces_cpp(n, pairs$from, pairs$to)

# A map in several pieces: an error that names the rows, or each piece joined to its nearest. Returns
# the pairs and, if any were added, a name for each added one and "" for the others.
join_islands <- function(pairs, geometry, islands, rows, call) {
  n <- length(rows)
  piece <- pieces(n, pairs)
  if (max(piece) == 1L) return(list(pairs = pairs, links = character()))
  apart <- which(piece != which.max(tabulate(piece)))
  if (islands == "error") {
    stop_geoseam(
      c(
        "The map is in {max(piece)} separate pieces.",
        "x" = "Apart from the largest piece: {rows_text(rows[apart])}.",
        "i" = "Use {.code islands = \"link\"} to join each piece to its nearest one, or give the links in {.arg nb}."
      ),
      "islands", call
    )
  }
  if (is.null(geometry)) {
    stop_geoseam("{.code islands = \"link\"} needs the geometry of the places to find the nearest ones.", "islands", call)
  }
  empty <- which(sf::st_is_empty(geometry))
  if (length(empty) > 0L) {
    stop_geoseam("Islands cannot be linked: {cli::qty(length(empty))}{rows_text(rows[empty])} {?has/have} an empty geometry.", "islands", call)
  }
  shape <- flat(geometry)
  if (is_longlat(geometry)) { # a degree of longitude is shorter than one of latitude
    box <- sf::st_bbox(shape)
    shape <- shape * matrix(c(cospi((box[["ymin"]] + box[["ymax"]]) / 360), 0, 0, 1), 2)
  }
  before <- length(pairs$from)
  repeat {
    piece <- pieces(n, pairs)
    count <- max(piece)
    if (count == 1L) break
    links <- vapply(setdiff(seq_len(count), which.max(tabulate(piece))), function(p) {
      inside <- which(piece == p)
      outside <- which(piece != p)
      near <- outside[sf::st_nearest_feature(shape[inside], shape[outside])]
      best <- which.min(sf::st_distance(shape[inside], shape[near], by_element = TRUE))
      c(inside[best], near[best])
    }, integer(2))
    pairs <- list(from = c(pairs$from, links[1, ]), to = c(pairs$to, links[2, ]))
  }
  new <- seq_along(pairs$from) > before
  link <- (as.double(pmin(pairs$from, pairs$to)) - 1) * n + pmax(pairs$from, pairs$to)
  all <- new_pairs(pairs$from, pairs$to, n)
  names <- character(length(all$from))
  names[match(link[new], (as.double(all$from) - 1) * n + all$to)] <-
    paste(pmin(rows[pairs$from[new]], rows[pairs$to[new]]), "to", pmax(rows[pairs$from[new]], rows[pairs$to[new]]))
  list(pairs = all, links = names)
}

# The length each pair of neighbours shares, in metres for longitude and latitude, else in map units.
border_lengths <- function(pairs, geometry, call) {
  dims <- if (is.null(geometry)) NA else sf::st_dimension(geometry)
  if (is.null(geometry) || !all(is.na(dims) | dims == 2L)) {
    stop_geoseam("{.code border = \"length\"} needs polygons.", "input", call)
  }
  n <- length(geometry)
  outline <- sf::st_boundary(flat(geometry))
  shared <- sf::st_intersection(outline, outline)
  idx <- attr(shared, "idx")
  once <- idx[, 1] < idx[, 2] & sf::st_dimension(shared) %in% 1L
  shared <- shared[once]
  key <- (as.double(idx[once, 1]) - 1) * n + idx[once, 2]
  if (is_longlat(geometry)) {
    sf::st_crs(shared) <- sf::st_crs(geometry)
    with_s2(size <- as.double(sf::st_length(shared)))
  } else {
    size <- as.double(sf::st_length(shared))
  }
  total <- numeric(length(pairs$from))
  at <- match(key, (as.double(pairs$from) - 1) * n + pairs$to)
  known <- !is.na(at)
  sums <- tapply(size[known], at[known], sum)
  total[as.integer(names(sums))] <- sums
  if (sum(total) == 0) {
    stop_geoseam("{.code border = \"length\"} found no shared borders: neighbours meet only at points, or not at all.", "input", call)
  }
  total
}

with_s2 <- function(code) {
  old <- suppressMessages(sf::sf_use_s2(TRUE))
  on.exit(suppressMessages(sf::sf_use_s2(old)))
  force(code)
}
