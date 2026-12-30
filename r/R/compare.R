#' What each option gives up
#'
#' Makes the regions again without each of the options used in a fit, one at a
#' time, to show how much variance explained the option gives up and how much
#' it moves the regions. Every row is a new search of the same length and seed.
#'
#' @details
#' Differences between searches are partly chance. With a low `effort` that
#' chance can be larger than what an option gives up.
#'
#' @param fit A fit from [geoseam()].
#'
#' @returns A tibble. The first row is the fit itself, and each row after it is
#'   the fit without one option:
#' * `without`, the option left out: `simplicity` (with the seams that depend
#'   on it), `compactness`, a seam, `min_size` or `max_size`.
#' * `k`, the number of regions.
#' * `variance_explained`, in percent, and `gain`, the points gained by leaving
#'   the option out.
#' * `border_complexity` and `sprawl`, in percent, as in [geoseam()].
#' * `moved`, the percent of places whose region is another one, after
#'   matching regions by the places they share.
#'
#' A row holds `NA` if no regions were found without the option.
#' @export
#' @examples
#' library(sf)
#' nc <- st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE)
#' fit <- geoseam(nc, c(BIR74, SID74), k = 5, simplicity = 0.4, min_size = 10,
#'   effort = 0.1, seed = 1)
#' compare_options(fit)
compare_options <- function(fit) {
  call <- rlang::current_env()
  if (!inherits(fit, "geoseam")) stop_geoseam("{.arg fit} must come from {.fn geoseam}.", "input", call)
  p <- fit$problem
  drop_seams <- function(p, j) {
    p$marks <- p$marks[, -j, drop = FALSE]
    p$strength <- p$strength[-j]
    p$never_cross <- p$never_cross[-j]
    p
  }
  others <- list()
  if (p$simplicity > 0) {
    q <- p
    if (any(!p$never_cross)) q <- drop_seams(p, which(!p$never_cross))
    q$simplicity <- 0
    others$simplicity <- q
  }
  if (p$compactness > 0) {
    q <- p
    q$compactness <- 0
    others$compactness <- q
  }
  for (j in seq_len(ncol(p$marks))) others[[paste("seam", colnames(p$marks)[j])]] <- drop_seams(p, j)
  for (limit in c("min_size", "max_size")) {
    if (!is.null(p[[limit]])) {
      q <- p
      q[limit] <- list(NULL)
      others[[limit]] <- q
    }
  }
  results <- lapply(others, function(q) {
    tryCatch(solve_problem(q, call), geoseam_error_not_found = function(e) NULL, geoseam_error_impossible = function(e) NULL)
  })
  results <- c(list(nothing = fit$result), results)
  read <- function(name, missing) vapply(results, function(r) r[[name]] %||% missing, missing, USE.NAMES = FALSE)
  explained <- read("variance_explained", NA_real_)
  tibble::tibble(
    without = names(results),
    k = read("k", NA_integer_),
    variance_explained = explained,
    gain = explained - explained[1],
    border_complexity = read("border_complexity", NA_real_),
    sprawl = read("sprawl", NA_real_),
    moved = vapply(results, function(r) if (is.null(r)) NA_real_ else moved(fit$result$labels, r$labels), 0, USE.NAMES = FALSE)
  )
}

# For each region of `b` the region of `a` it stands for, the largest overlaps matched first. NA if none is left that it
# shares a place with.
match_regions <- function(a, b) {
  shared <- unclass(table(factor(a, seq_len(max(a))), factor(b, seq_len(max(b)))))
  out <- rep(NA_integer_, ncol(shared))
  while (max(shared) > 0L) {
    at <- arrayInd(which.max(shared), dim(shared))
    out[at[2]] <- at[1]
    shared[at[1], ] <- 0L
    shared[, at[2]] <- 0L
  }
  out
}

# Percent of places outside the region matched to theirs.
moved <- function(a, b) {
  now <- match_regions(a, b)[b]
  100 * mean(is.na(now) | now != a)
}
