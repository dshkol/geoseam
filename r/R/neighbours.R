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

# The middle of each place, to measure how far regions sprawl: in map units, or for longitude and latitude as a point on
# a globe, rounded to a millimetre so that it is the same in Python. NULL if a place has no location.
locations <- function(geometry) {
  if (is.null(geometry)) return(NULL)
  shape <- flat(geometry)
  if (any(sf::st_is_empty(shape))) return(NULL)
  at <- unname(sf::st_coordinates(sf::st_centroid(shape)))[, 1:2, drop = FALSE]
  if (!is_longlat(geometry)) return(at)
  at <- at * pi / 180
  globe <- cbind(cos(at[, 2]) * cos(at[, 1]), cos(at[, 2]) * sin(at[, 1]), sin(at[, 2]))
  floor(globe * 2^33 + 0.5) / 2^33
}

new_pairs <- function(from, to, n) {
  low <- pmin(from, to)
  high <- pmax(from, to)
  key <- (as.double(low) - 1) * n + high
  keep <- which(low != high & !duplicated(key))
  keep <- keep[order(key[keep])]
  list(from = as.integer(low[keep]), to = as.integer(high[keep]))
}

pick_pairs <- function(pairs, keep) list(from = pairs$from[keep], to = pairs$to[keep])

# Places are neighbours when they share an edge, or with `corners` also when they only touch at a point.
pairs_from_polygons <- function(geometry, corners, call) {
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
  shape <- flat(geometry)
  found <- if (corners) {
    list(sf::st_intersects(shape))
  } else { # their edges meet along a line, or the places overlap
    lapply(c("****1****", "T********"), function(p) sf::st_relate(shape, shape, pattern = p))
  }
  from <- unlist(lapply(found, function(v) rep(seq_along(v), lengths(v))))
  new_pairs(from, unlist(found), length(geometry))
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

# A map in several pieces is an error that names the rows, unless they are to be linked.
# `touching` gives the pairs with corners, if those were not counted.
check_islands <- function(pairs, rows, call, touching = NULL) {
  piece <- pieces(length(rows), pairs)
  if (max(piece) == 1L) return(invisible())
  apart <- which(piece != which.max(tabulate(piece)))
  fewer <- !is.null(touching) && max(pieces(length(rows), touching())) < max(piece)
  stop_geoseam(
    c(
      "The map is in {max(piece)} separate pieces.",
      "x" = "Apart from the largest piece: {rows_text(rows[apart])}.",
      "i" = "Use {.code islands = \"link\"} to join each piece to its nearest one, or give the links in {.arg nb}.",
      "i" = if (fewer) "Some touch at a corner; {.code corners = TRUE} counts that as being neighbours."
    ),
    "islands", call
  )
}

# The links that join each piece to the nearest place on the same side of every seam in `never`: the
# same area, or for barriers a link that does not cross them. `blocked` are the pairs such a seam
# separates, so a piece can also be cut off inside its own area. One with nowhere to go stays apart.
# A link past the end of a barrier has to stay on the map, `all` with the places left out; otherwise it
# would go round the outside and join the two sides. Only pieces apart without the barrier can leave it.
join_islands <- function(pairs, blocked, never, geometry, all, rows, call) {
  n <- length(rows)
  links <- list(from = integer(), to = integer())
  open <- pick_pairs(pairs, !blocked)
  if (max(pieces(n, open)) == 1L) return(links)
  area <- rep("", n)
  for (s in never) if (!is.null(s$id)) area <- paste(area, match(s$id, unique(s$id)))
  near <- pick_pairs(pairs, area[pairs$from] == area[pairs$to]) # as if there were no barriers
  walls <- lapply(Filter(function(s) !is.null(s$layer), never), function(s) s$layer)
  if (length(walls) > 0L) {
    points <- inner_points(geometry, call)
    land <- outline_of(all)
    part <- parts_of(land, walls, points)
  }
  shape <- NULL
  hopeless <- character()
  repeat {
    piece <- pieces(n, Map(c, open, links))
    whole <- pieces(n, Map(c, near, links))
    found <- list()
    for (here in split(seq_len(n), area)) {
      size <- table(piece[here])
      if (length(size) == 1L) next
      if (is.null(shape)) shape <- link_shapes(geometry, rows, call)
      for (p in as.integer(names(size))[-which.max(size)]) {
        inside <- here[piece[here] == p]
        outside <- here[piece[here] != p]
        free <- NULL
        if (length(walls) > 0L) {
          outside <- outside[part[outside] %in% part[inside] | whole[outside] != whole[inside[1]]]
          free <- function(from, to) {
            ways <- segments_between(list(from = from, to = to), points)
            on_land <- seq_along(from) %in% unlist(sf::st_covers(land, ways))
            (on_land | whole[from] != whole[to]) & !Reduce(`|`, lapply(walls, function(wall) crossed(ways, wall)))
          }
        }
        key <- paste(inside[1], length(inside), length(outside))
        if (length(outside) == 0L || key %in% hopeless) next
        link <- nearest_link(inside, outside, shape, free)
        if (is.null(link)) hopeless <- c(hopeless, key) else found <- c(found, list(link))
      }
    }
    if (length(found) == 0L) return(links)
    found <- do.call(rbind, found)
    # one at a time with barriers: each link decides what counts as an island for the next
    if (length(walls) > 0L) found <- found[which.min(found[, 3]), , drop = FALSE]
    links <- new_pairs(c(links$from, found[, 1]), c(links$to, found[, 2]), n)
  }
}

# The geometry to measure the distance between pieces on.
link_shapes <- function(geometry, rows, call) {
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
  shape
}

# The shortest link from one set of places to another, and its length; NULL if none of them is free.
nearest_link <- function(inside, outside, shape, free) {
  near <- outside[sf::st_nearest_feature(shape[inside], shape[outside])]
  far <- sf::st_distance(shape[inside], shape[near], by_element = TRUE)
  best <- which.min(far)
  # Several places can be equally near, for instance at a corner. Take the first, whatever order the tree has.
  to <- outside[which.min(sf::st_distance(shape[inside[best]], shape[outside]))]
  if (is.null(free) || free(inside[best], to)) return(cbind(inside[best], to, far[best]))
  far <- sf::st_distance(shape[inside], shape[outside])
  ways <- order(far)
  for (some in split(ways, ceiling(seq_along(ways) / 1000))) {
    from <- inside[(some - 1) %% length(inside) + 1]
    to <- outside[(some - 1) %/% length(inside) + 1]
    first <- which(free(from, to))[1]
    if (!is.na(first)) return(cbind(from[first], to[first], far[some[first]]))
  }
  NULL
}

# The land the places cover, without its holes.
outline_of <- function(geometry) {
  shape <- flat(geometry)
  shape <- shape[!sf::st_is_empty(shape)]
  if (!all(sf::st_dimension(shape) == 2L)) return(sf::st_buffer(sf::st_convex_hull(sf::st_union(shape)), 1e-6))
  land <- tryCatch(sf::st_union(shape), error = function(e) sf::st_union(sf::st_make_valid(shape)))
  land <- sf::st_cast(sf::st_cast(land, "MULTIPOLYGON"), "POLYGON")
  sf::st_union(sf::st_sfc(lapply(land, function(p) sf::st_polygon(p[1]))))
}

# Which part of the land each point is in, once the walls cut it up. No link on the land leads from one
# part to another, which saves trying them all.
parts_of <- function(land, walls, points) {
  lines <- lapply(walls, function(wall) {
    wall <- wall[lengths(sf::st_intersects(wall, land)) > 0L]
    solid <- sf::st_dimension(wall) == 2L
    c(sf::st_boundary(wall[solid]), wall[!solid])
  })
  at <- sf::st_sfc(lapply(seq_len(nrow(points)), function(i) sf::st_point(points[i, ])))
  parts <- sf::st_collection_extract(sf::st_polygonize(sf::st_union(do.call(c, c(list(sf::st_boundary(land)), lines)))), "POLYGON")
  vapply(sf::st_within(at, parts), function(v) if (length(v) > 0L) v[1] else 0L, 0L)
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
