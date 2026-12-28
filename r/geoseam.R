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
  if (nrow(X) == 0 || ncol(X) == 0) stop("X must have at least one row and one column")
  if (!all(is.finite(X))) stop("X has missing or infinite values; fill them or leave those places out first")
  out <- matrix(0, nrow = nrow(X), ncol = ncol(X))
  for (j in seq_len(ncol(X))) {
    col <- X[, j]
    if (min(col) == max(col)) next
    mx <- max(abs(col))
    sc <- col / mx
    cc <- sc - mean(sc)
    if (standardize) {
      s <- sqrt(mean(cc^2))
      out[, j] <- if (s > 0) cc / s else 0
    } else {
      out[, j] <- cc * mx
    }
  }
  unname(out)
}

.geoseam_edges <- function(nb, n) {
  if (!is.list(nb) || is.data.frame(nb)) stop("nb must be a list of 1-based neighbour vectors (such as spdep::poly2nb), not a data.frame")
  if (length(nb) != n) stop(length(nb), " sets of neighbours for ", n, " places")
  for (i in seq_len(n)) {
    v <- nb[[i]]
    if (length(v) == 0) next
    if (!is.numeric(v) || anyNA(v) || any(!is.finite(v)) || any(v != floor(v))) stop("neighbours must be whole numbers from 1 to ", n)
    if (any(v < 0) || any(v > n)) stop("neighbours must be row numbers from 1 to ", n)
  }
  a <- rep(seq_len(n), lengths(nb)); b <- as.integer(unlist(nb))
  keep <- b > 0L & a != b; a <- a[keep]; b <- b[keep]   # spdep writes 0 for "none"
  if (length(a) == 0) return(matrix(integer(0), nrow = 0, ncol = 2))
  unique(cbind(pmin(a, b), pmax(a, b)))
}

geoseam_check <- function(nb, labels, k = NULL, weights = NULL, lower = NULL, upper = NULL) {
  n <- length(labels)
  e <- .geoseam_edges(nb, n)
  g <- match(labels, unique(labels)); m <- max(g); bad <- character(0)
  if (!is.null(k)) {
    lo <- k[1]; hi <- if (length(k) == 1) k[1] else k[2]
    if (m < lo || m > hi) bad <- c(bad, sprintf("%d regions where %s were asked for", m, paste(k, collapse = " to ")))
  }
  keep <- if (nrow(e) > 0) g[e[, 1]] == g[e[, 2]] else logical(0)
  if (max(.geoseam_pieces(e[keep, , drop = FALSE], n)) != m) bad <- c(bad, "a region is in more than one piece")
  w <- if (is.null(weights)) rep(1, n) else as.numeric(weights)
  wt <- as.numeric(rowsum(w, g))
  if (!is.null(lower) && any(wt < lower * (1 - 1e-9))) bad <- c(bad, sprintf("a region is under the lower limit: %g against %g", min(wt), lower))
  if (!is.null(upper) && any(wt > upper * (1 + 1e-9))) bad <- c(bad, sprintf("a region is over the upper limit: %g against %g", max(wt), upper))
  bad
}

# X: one row per place, one column per variable. nb: a list, element i holding the row numbers of the
# neighbours of place i (an spdep nb object is one). k: the number of regions, or c(fewest, most).
# weights, lower, upper: limits on the total weight of a region. seconds: how long to search.
geoseam <- function(X, nb, k, weights = NULL, lower = NULL, upper = NULL, seconds = 5 + 5 * nrow(X) / 1000, seed = 0,
                    standardize = TRUE, solver = Sys.getenv("GEOSEAM_BIN", file.path(.geoseam_home, "src", "geoseam"))) {
  X <- as.matrix(X); force(seconds); X <- .geoseam_columns(X, standardize); n <- nrow(X)
  if (!file.exists(solver)) stop("the solver is not at ", solver, "; build it with: sh src/build.sh")
  e <- .geoseam_edges(nb, n)
  g <- .geoseam_pieces(e, n); if (max(g) > 1) stop("the map is in ", max(g), " separate pieces; link them or run each on its own")
  if (!is.numeric(k) || !(length(k) %in% c(1L, 2L)) || anyNA(k) || any(!is.finite(k)) || any(k != floor(k))) stop("k must be a whole number or c(fewest, most)")
  k <- as.integer(k)
  lo <- k[1]; hi <- if (length(k) == 1L) k[1] else k[2]
  if (lo < 1L || hi > n || lo > hi) stop("cannot make ", paste(k, collapse = " to "), " regions from ", n, " places")
  if (!is.null(lower) && (!is.numeric(lower) || length(lower) != 1L || !is.finite(lower) || lower < 0)) stop("lower must be a finite non-negative number")
  if (!is.null(upper) && (!is.numeric(upper) || length(upper) != 1L || !is.finite(upper) || upper < 0)) stop("upper must be a finite non-negative number")
  if (!is.null(lower) && !is.null(upper) && lower > upper) stop("lower cannot exceed upper")
  if (!is.numeric(seconds) || length(seconds) != 1L || !is.finite(seconds) || seconds < 0.3) stop("seconds must be finite and at least 0.3")
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed != floor(seed)) stop("seed must be an integer")
  if (is.null(weights)) weights <- rep(1, n)
  if (length(weights) != n || !all(is.finite(weights)) || any(weights < 0)) stop("weights must be one number per place, none negative or missing")
  num <- function(v) formatC(v, digits = 17, format = "g", width = 1)
  pairs <- function(m) if (nrow(m) == 0) "[]" else paste0("[", paste0("[", apply(m, 1, paste, collapse = ","), "]", collapse = ","), "]")
  lim <- function(v) if (is.null(v)) "null" else num(v)
  task <- tempfile(fileext = ".json"); out <- tempfile(fileext = ".json"); on.exit(unlink(c(task, out)))
  writeLines(paste0('{"problem":{"k":', if (lo == hi) lo else paste0("[", lo, ",", hi, "]"), ',"lower":', lim(lower), ',"upper":', lim(upper), '},"instance":{"n":', n,
    ',"edges":', pairs(matrix(as.character(e - 1L), ncol = 2)), ',"x":', pairs(matrix(num(X), nrow = n)), ',"w":[', paste(num(weights), collapse = ","), "]}}"), task)
  status <- system2(solver, c("--method", "evolve", "--task", shQuote(task), "--out", shQuote(out), "--seed", formatC(seed, format = "f", digits = 0), "--deadline", seconds))
  if (status != 0 || !file.exists(out)) stop("no valid regions found in ", seconds, " seconds; with limits on weight, try more time or looser limits")
  lab <- as.integer(strsplit(gsub("[][]", "", paste(readLines(out, warn = FALSE), collapse = "")), ",")[[1]])
  lab <- match(lab, unique(lab))
  bad <- geoseam_check(nb, lab, k = c(lo, hi), weights = weights, lower = lower, upper = upper)
  if (length(bad) > 0) stop("the solver returned an invalid answer, which is a bug: ", paste(bad, collapse = "; "))
  lab
}

.geoseam_pieces <- function(e, n) {
  nb <- if (nrow(e) > 0) split(c(e[, 2], e[, 1]), factor(c(e[, 1], e[, 2]), levels = seq_len(n))) else vector("list", n)
  g <- integer(n); p <- 0L
  for (s in seq_len(n)) if (g[s] == 0L) { p <- p + 1L; q <- s; g[s] <- p; while (length(q)) { q <- unique(unlist(nb[q], use.names = FALSE)); q <- q[g[q] == 0L]; g[q] <- p } }
  g
}

geoseam_cost <- function(X, labels, standardize = TRUE) {
  X <- .geoseam_columns(X, standardize); g <- match(labels, unique(labels))
  if (length(g) != nrow(X)) stop(length(g), " labels for ", nrow(X), " places")
  mx <- max(abs(X)); if (mx == 0) return(0)
  Xs <- X / mx
  total <- sum(Xs^2); if (total == 0) return(0)
  means <- rowsum(Xs, g) / tabulate(g); 100 * sum((Xs - means[as.character(g), , drop = FALSE])^2) / total
}
