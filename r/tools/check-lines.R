# How well seam() reads lines that do not quite sit on the borders of the places: the county lines of the
# Philadelphia area, simplified and shifted, against the pairs of tracts known to be in different counties.
#   Rscript tools/check-lines.R philadelphia.geojson      (a GeoJSON of tracts in metres, with GEOID)
suppressMessages(library(sf))
library(geoseam)
p <- st_read(commandArgs(TRUE)[1], quiet = TRUE)
st_crs(p) <- NA
st_crs(p) <- 26918
p$one <- seq_len(nrow(p))
nb <- unclass(st_relate(p, pattern = "F***1****"))
e <- cbind(rep(seq_along(nb), lengths(nb)), unlist(nb))
e <- e[e[, 1] < e[, 2], ]
county <- substr(p$GEOID, 3, 5)
g <- st_geometry(p)
shared <- st_union(do.call(c, lapply(which(county[e[, 1]] != county[e[, 2]]), function(i) st_intersection(g[e[i, 1]], g[e[i, 2]]))))
shared <- st_union(st_collection_extract(shared, "LINESTRING"))
moved <- function(by, tolerance) st_sfc(st_simplify(shared, dTolerance = tolerance)[[1]] + c(by, by), crs = 26918)
lines <- list("on the borders" = shared, "off by up to 50 m" = moved(20, 40), "off by up to 150 m" = moved(60, 100))
in_degrees <- lapply(lines, st_transform, crs = 4326)
for (degrees in c(FALSE, TRUE)) for (n in names(lines)) {
  line <- (if (degrees) in_degrees else lines)[[n]]
  fit <- geoseam(p, one, k = 20, nb = nb, islands = "link", compactness = 0.1, seams = seam(line), effort = 0.001, seed = 1)
  pairs <- fit$problem$pairs
  on <- fit$problem$marks[, 1]
  true <- county[pairs$from] != county[pairs$to]
  cat(sprintf("%-20s%s %d pairs, %d true, %d marked: found %.1f%%, of those marked %.1f%% right\n", n, if (degrees) " (line in degrees)" else "", length(on), sum(true), sum(on), 100 * mean(on[true]), 100 * mean(true[on])))
}
