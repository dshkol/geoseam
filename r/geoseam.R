# geoSEAM from R. No packages needed. Build the solver first: sh src/build.sh
#
#   source("r/geoseam.R")
#   nb     <- spdep::poly2nb(map)                 # or a list of each row's neighbours
#   labels <- geoseam(X, nb, k = 12)
#   geoseam_cost(X, labels)                       # variation left inside regions, % of all there is
#   geoseam_cost(X_again, labels)                 # judged on a second measurement of the same places

.geoseam_home <- local({ f <- NULL; for (i in seq_len(sys.nframe())) if (!is.null(sys.frame(i)$ofile)) f <- sys.frame(i)$ofile
  if (is.null(f)) getwd() else dirname(dirname(normalizePath(f))) })

.geoseam_columns <- function(X, standardize) {
  X <- as.matrix(X); storage.mode(X) <- "double"
  if (!all(is.finite(X))) stop("X has missing or infinite values; fill them or leave those places out first")
  X <- sweep(X, 2, colMeans(X))
  if (standardize) { s <- sqrt(colMeans(X^2)); X <- sweep(X, 2, ifelse(s > 0, s, 1), "/") }
  unname(X)
}

# X: one row per place, one column per variable. nb: a list, element i holding the row numbers of the
# neighbours of place i (an spdep nb object is one). k: the number of regions, or c(fewest, most).
# weights, lower, upper: limits on the total weight of a region. seconds: how long to search.
geoseam <- function(X, nb, k, weights = NULL, lower = NULL, upper = NULL, seconds = 5 + 5 * nrow(X) / 1000, seed = 0,
                    standardize = TRUE, solver = Sys.getenv("GEOSEAM_BIN", file.path(.geoseam_home, "src", "geoseam"))) {
  X <- as.matrix(X); force(seconds); X <- .geoseam_columns(X, standardize); n <- nrow(X)
  if (!file.exists(solver)) stop("the solver is not at ", solver, "; build it with: sh src/build.sh")
  if (length(nb) != n) stop(length(nb), " sets of neighbours for ", n, " places")
  a <- rep(seq_len(n), lengths(nb)); b <- as.integer(unlist(nb)); keep <- b > 0L & a != b; a <- a[keep]; b <- b[keep]   # spdep writes 0 for "none"
  if (any(b > n)) stop("neighbours must be row numbers from 1 to ", n)
  e <- unique(cbind(pmin(a, b), pmax(a, b)))
  g <- .geoseam_pieces(e, n); if (max(g) > 1) stop("the map is in ", max(g), " separate pieces; link them or run each on its own")
  k <- as.integer(k); if (min(k) < 1 || max(k) > n) stop("cannot make ", paste(k, collapse = " to "), " regions from ", n, " places")
  if (is.null(weights)) weights <- rep(1, n)
  if (length(weights) != n || !all(is.finite(weights)) || any(weights < 0)) stop("weights must be one number per place, none negative or missing")
  num <- function(v) formatC(v, digits = 17, format = "g", width = 1); pairs <- function(m) paste0("[", paste0("[", apply(m, 1, paste, collapse = ","), "]", collapse = ","), "]")
  lim <- function(v) if (is.null(v)) "null" else num(v)
  task <- tempfile(fileext = ".json"); out <- tempfile(fileext = ".json"); on.exit(unlink(c(task, out)))
  writeLines(paste0('{"problem":{"k":', if (length(k) == 1) k else paste0("[", k[1], ",", k[2], "]"), ',"lower":', lim(lower), ',"upper":', lim(upper), '},"instance":{"n":', n,
    ',"edges":', pairs(matrix(as.character(e - 1L), ncol = 2)), ',"x":', pairs(matrix(num(X), nrow = n)), ',"w":[', paste(num(weights), collapse = ","), "]}}"), task)
  status <- system2(solver, c("--method", "evolve", "--task", shQuote(task), "--out", shQuote(out), "--seed", as.integer(seed), "--deadline", seconds))
  if (status != 0 || !file.exists(out)) stop("no valid regions found in ", seconds, " seconds; with limits on weight, try more time or looser limits")
  lab <- as.integer(strsplit(gsub("[][]", "", paste(readLines(out, warn = FALSE), collapse = "")), ",")[[1]])
  match(lab, unique(lab))
}

.geoseam_pieces <- function(e, n) {
  nb <- split(c(e[, 2], e[, 1]), factor(c(e[, 1], e[, 2]), levels = seq_len(n))); g <- integer(n); p <- 0L
  for (s in seq_len(n)) if (g[s] == 0L) { p <- p + 1L; q <- s; g[s] <- p; while (length(q)) { q <- unique(unlist(nb[q], use.names = FALSE)); q <- q[g[q] == 0L]; g[q] <- p } }
  g
}

geoseam_cost <- function(X, labels, standardize = TRUE) {
  X <- .geoseam_columns(X, standardize); g <- match(labels, unique(labels))
  if (length(g) != nrow(X)) stop(length(g), " labels for ", nrow(X), " places")
  means <- rowsum(X, g) / tabulate(g); 100 * sum((X - means[as.character(g), , drop = FALSE])^2) / sum(X^2)
}
