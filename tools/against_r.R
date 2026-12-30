# The R side of against_r.py, which runs it: Rscript against_r.R folder variables few effort jobs
suppressPackageStartupMessages({library(sf); library(geoseam)})
a <- commandArgs(TRUE)
d <- a[1]
variables <- strsplit(a[2], ",")[[1]]
few <- as.numeric(a[3])
read <- function(layer) st_read(file.path(d, "map.gpkg"), layer = layer, quiet = TRUE)
places <- read("places")
areas <- read("areas")
lines <- read("lines")

run <- function(..., k = 8) {
  suppressMessages(suppressWarnings(
    geoseam(places, all_of(variables), k = k, na = "omit", islands = "link", effort = as.numeric(a[4]), seed = 1, ...),
    classes = "geoseam_warning_seam"
  ))
}
cases <- list( # the same as in against_r.py
  "defaults" = \() run(),
  "simplicity 0" = \() run(simplicity = 0),
  "range of k, weight, min_size" = \() run(k = c(4, 10), weight = weight, min_size = few),
  "column, strength 0.5" = \() run(seams = seam(group, 0.5)),
  "column, strength 2" = \() run(seams = seam(group, 2)),
  "column, strength 4" = \() run(seams = seam(group, 4)),
  "lines" = \() run(seams = seam(lines, 2)),
  "areas" = \() run(seams = seam(areas, 2)),
  "column, never crossed" = \() run(seams = seam(group, never_cross = TRUE)),
  "lines, never crossed" = \() run(seams = seam(lines, never_cross = TRUE)),
  "areas, never crossed" = \() run(seams = seam(areas, never_cross = TRUE)),
  "border length" = \() run(border = "length"),
  "all at once" = \() run(border = "length", min_size = 5, seams = list(seam(group, 0.5), seam(lines, 3)), simplicity = 0.8),
  "not standardized" = \() run(standardize = FALSE),
  "corners" = \() run(corners = TRUE),
  "k 20" = \() run(k = 20),
  "compactness 1" = \() run(compactness = 1),
  "compactness 3, simplicity 0" = \() run(compactness = 3, simplicity = 0)
)
save <- function(name, part, v) writeBin(as.double(v), file.path(d, paste0(name, ".", part)))
done <- parallel::mclapply(names(cases), mc.cores = as.integer(a[5]), mc.preschedule = FALSE, FUN = \(name) {
  fit <- cases[[name]]()
  p <- fit$problem
  given <- geoseam:::core_values(p)
  open <- rowSums(p$marks[, p$never_cross, drop = FALSE]) == 0
  save(name, "pairs", rbind(p$pairs$from[open], p$pairs$to[open]))
  save(name, "values", t(given$values))
  save(name, "prices", geoseam:::border_prices(p)[open] / given$total)
  save(name, "weight", p$weight)
  save(name, "labels", ifelse(is.na(fit$region), 0, as.integer(fit$region)))
  settled <- stability(fit, times = 3, effort = as.numeric(a[4]) / 3, seed = 2, progress = FALSE)
  save(name, "stability", c(t(settled$held), settled$split))
  TRUE
})
failed <- !vapply(done, isTRUE, NA)
if (any(failed)) {
  print(done[failed])
  quit(status = 1)
}
