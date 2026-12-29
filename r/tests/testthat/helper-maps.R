# Squares of side 1, `cols` in a row, numbered along the rows; with a west-east and a south-north value.
squares <- function(rows, cols, crs = sf::NA_crs_) {
  at <- expand.grid(col = seq_len(cols), row = seq_len(rows))
  shape <- Map(function(x, y) {
    sf::st_polygon(list(cbind(c(x - 1, x, x, x - 1, x - 1), c(y - 1, y - 1, y, y, y - 1))))
  }, at$col, at$row)
  sf::st_sf(col = at$col, row = at$row, a = sin(at$col) + at$row / 3, b = cos(at$row * at$col), geometry = sf::st_sfc(shape, crs = crs))
}

line <- function(..., crs = sf::NA_crs_) sf::st_sfc(sf::st_linestring(rbind(...)), crs = crs)

nc_map <- function() {
  nc <- sf::st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE)
  nc$sids <- 1000 * nc$SID74 / nc$BIR74
  nc$nonwhite <- nc$NWBIR74 / nc$BIR74
  nc
}

# For each place those with some length of border in common, and itself.
sharing <- function(map) {
  shape <- sf::st_set_crs(sf::st_geometry(map), NA)
  near <- sf::st_intersects(shape)
  lapply(seq_along(near), function(i) {
    long <- vapply(near[[i]], function(j) j == i || any(sf::st_dimension(sf::st_intersection(shape[i], shape[j])) >= 1), NA)
    near[[i]][long]
  })
}

quick <- function(...) geoseam(..., effort = 0.2, seed = 1)

regions_of <- function(fit) as.integer(fit$region)

# Checked from the definition: every region in one piece, by growing it from its first place.
connected <- function(region, nb) {
  all(vapply(split(seq_along(region), region), function(places) {
    reached <- places[1]
    repeat {
      more <- setdiff(intersect(unlist(nb[reached]), places), reached)
      if (length(more) == 0L) break
      reached <- c(reached, more)
    }
    length(reached) == length(places)
  }, NA))
}

pairs_marked <- function(fit) glance(fit)$seam_pairs[[1]]$pairs
