#' What each option costs
#'
#' Makes the regions again without each of the options used in a fit, one at a
#' time, to show what the option costs in variance explained and how much it
#' moves the regions. Every row is a new search of the same length and seed.
#'
#' @details
#' Differences between searches are partly chance. With a low `effort` that
#' chance can be larger than the cost of an option.
#'
#' @param fit A fit from [geoseam()].
#'
#' @returns A tibble. The first row is the fit itself, and each row after it is
#'   the fit without one option:
#' * `without`, the option left out: `compactness` (with the seams that depend
#'   on it), a seam, `min_size` or `max_size`.
#' * `k`, the number of regions.
#' * `variance_explained`, in percent, and `gain`, the points gained by leaving
#'   the option out.
#' * `borders_cut`, in percent.
#' * `moved`, the percent of places whose region is another one, after
#'   matching regions by the places they share.
#'
#' A row holds `NA` if no regions were found without the option.
#' @export
#' @examples
#' library(sf)
#' nc <- st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE)
#' fit <- geoseam(nc, c(BIR74, SID74), k = 5, compactness = 0.4, min_size = 10,
#'   effort = 0.02, seed = 1)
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
  if (p$compactness > 0) {
    q <- p
    if (any(!p$never_cross)) q <- drop_seams(p, which(!p$never_cross))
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
    borders_cut = read("borders_cut", NA_real_),
    moved = vapply(results, function(r) if (is.null(r)) NA_real_ else moved(fit$result$labels, r$labels), 0, USE.NAMES = FALSE)
  )
}

# Percent of places outside the region matched to theirs, the largest overlaps matched first.
moved <- function(a, b) {
  shared <- table(a, b)
  kept <- 0
  while (length(shared) > 0L && max(shared) > 0L) {
    at <- arrayInd(which.max(shared), dim(shared))
    kept <- kept + shared[at]
    shared <- shared[-at[1], -at[2], drop = FALSE]
  }
  100 * (1 - kept / length(a))
}
