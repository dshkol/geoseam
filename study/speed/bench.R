# How long geoseam() takes, whole calls with bench: Rscript study/speed/bench.R [runs of each, default 5]
# The maps are drawn here and need no download. About 45 seconds for each run of everything; use a quiet computer.
# bench::mark() stops if the regions differ between numbers of cores.
library(sf)
library(geoseam)

runs <- as.integer(c(commandArgs(TRUE), 5)[1])
folder <- "study/speed"

# n irregular places that fill a square, with six variables that change smoothly over it, and noise.
draw_map <- function(n) {
  set.seed(n)
  points <- st_sfc(st_multipoint(matrix(runif(2 * n), ncol = 2)))
  frame <- st_as_sfc(st_bbox(c(xmin = 0, ymin = 0, xmax = 1, ymax = 1)))
  shape <- st_intersection(st_collection_extract(st_voronoi(points, frame)), frame)
  at <- st_coordinates(st_centroid(shape))
  values <- replicate(6, sin(at %*% rnorm(2, sd = 5) + runif(1, 0, 6))[, 1] + rnorm(nrow(at), sd = 0.5))
  st_sf(as.data.frame(values), geometry = shape)
}

timings <- bench::press(
  places = c(100, 500, 1000, 3000),
  {
    map <- draw_map(places)
    stopifnot(nrow(map) == places)
    fit <- function(cores) geoseam(map, V1:V6, k = 10, min_size = 0, seed = 1, cores = cores)$region
    bench::mark(
      `1 core` = fit(1), `2 cores` = fit(2), `4 cores` = fit(4),
      iterations = runs, check = TRUE, memory = FALSE, filter_gc = FALSE
    )
  }
)

each <- do.call(rbind, Map(function(e, n, t) data.frame(places = n, cores = as.integer(sub(" .*", "", e)), run = seq_along(t), seconds = round(as.numeric(t), 4)),
  as.character(timings$expression), timings$places, timings$time))
write.csv(each, file.path(folder, "times.csv"), row.names = FALSE, quote = FALSE)

shown <- timings[c("expression", "places", "min", "median", "itr/sec", "n_itr")]
sink(file.path(folder, "bench.txt"))
print(shown, n = Inf)
cat("\ngeoseam ", as.character(packageVersion("geoseam")), ", ", R.version.string, ", ", R.version$platform, "\n", sep = "")
sink()
cat(readLines(file.path(folder, "bench.txt")), sep = "\n")
