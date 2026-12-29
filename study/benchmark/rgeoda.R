# rgeoda methods for run.py: Rscript rgeoda.R METHOD FOLDER K SECONDS SEED. Columns are used as given (scale_method "raw").
# redcap-azp: REDCAP with Ward linkage, then azp_sa from that start at its default cooling, repeated with new seeds until the time is up.
suppressWarnings(suppressPackageStartupMessages(library(rgeoda))); t0 <- proc.time()[["elapsed"]]
a <- commandArgs(TRUE); k <- as.integer(a[3]); limit <- as.numeric(a[4]); seed <- as.integer(a[5])
x <- read.csv(file.path(a[2], "x.csv"), header = FALSE); e <- as.matrix(read.csv(file.path(a[2], "e.csv"), header = FALSE)); n <- nrow(x)
nb <- split(c(e[, 2], e[, 1]), factor(c(e[, 1], e[, 2]), levels = seq_len(n)))
w <- create_weights(as.numeric(n)); for (i in seq_len(n)) set_neighbors(w, i, as.integer(sort(nb[[i]]))); update_weights(w)
cost <- function(g) { m <- rowsum(as.matrix(x), g) / as.vector(table(g)); sum((as.matrix(x) - m[as.character(g), , drop = FALSE])^2) }
save <- function(g) writeLines(as.character(g), file.path(a[2], "labels.csv"))
if (a[1] == "skater") { save(skater(k, w, x, scale_method = "raw", cpu_threads = 1)$Clusters) } else {
  start <- redcap(k, w, x, method = "fullorder-wardlinkage", scale_method = "raw", cpu_threads = 1)$Clusters; best <- NULL; longest <- 0
  while (is.null(best) || proc.time()[["elapsed"]] - t0 + longest < limit) {
    t1 <- proc.time()[["elapsed"]]; g <- azp_sa(k, w, x, cooling_rate = 0.85, initial_regions = start, scale_method = "raw", random_seed = seed)$Clusters
    if (is.null(best) || cost(g) < cost(best)) best <- g
    longest <- max(longest, proc.time()[["elapsed"]] - t1); seed <- seed + 1003L
  }
  save(best)
}
