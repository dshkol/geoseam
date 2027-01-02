#' How settled each border and each place is
#'
#' Draws the regions again many times, each time with a little noise added to
#' the data, and counts how often every border comes back and every place stays
#' in its region. The regions of the fit and your data stay as they are.
#'
#' @section This takes a while:
#' Every redraw is a full search, so 50 redraws take about 50 times as long as
#' the fit did: under a minute for 200 places, several minutes for 3,000. A message
#' says how long to expect when it is more than half a minute, and a progress
#' bar shows the time left. To make it shorter, lower `times` or `effort`, or give
#' more `cores`. It can be interrupted at any time, but then nothing is returned.
#'
#' @section What the shares mean:
#' A share is the percent of redraws at the noise you chose, and not the chance
#' that a border is right. More noise makes everything look less settled, so
#' `noise` matters more than any other option here. The default is a judgement;
#' if your data come with standard errors, give those instead.
#'
#' With 50 redraws a share near 50 percent is uncertain by about 14 points either
#' way, and with 200 by about 7.
#'
#' @param fit A fit from [geoseam()].
#' @param noise How much noise to add. One number is a share of the spread of
#'   each variable: 0.25 adds noise with a quarter of its standard deviation. Or a
#'   data frame with the standard error of every value: one row for each row of
#'   the data, and a column for each variable, with the variable's name. A
#'   margin of error from the American Community Survey is 1.645 standard errors.
#' @param times How many redraws.
#' @param ... Not used; the arguments that follow must be named.
#' @param effort,cores As in [geoseam()]. By default those of the fit. A lower
#'   `effort` is quicker, and then some changes come from the search and not from
#'   the noise; `noise = 0` shows how many.
#' @param seed A whole number that decides the noise and the searches. By
#'   default it is drawn from R's generator, so [set.seed()] works.
#' @param progress Show a progress bar? It appears after a few seconds.
#'
#' @details
#' All options of the fit are used again. The number of regions is kept at
#' the one the fit has, also if `k` was a range. The regions of each redraw are
#' matched to those of the fit by the places they share, the largest overlaps
#' first.
#'
#' @returns A `geoseam_stability` object, for:
#' * `augment()`: the data with `.region`; `.stays`, the percent of redraws in which
#'   the place is in that region; `.runner_up`, the region it is in most often
#'   otherwise; and `.runner_up_share`, the percent of redraws in which it is there.
#'   `st_as_sf()` and `as.data.frame()` return the same as an sf object and a data frame.
#' * `tidy()`: a row for each pair of neighbours with a border between them in the
#'   fit or in any redraw. `.from` and `.to` are row numbers, `.redraws` is the
#'   percent of redraws with a border there, and `.drawn` says if the fit has it.
#'   If the data has a geometry it has the line the two places share, empty if there is none.
#' * `glance()`: one row with `times`; `stays`, the average of `.stays`;
#'   `under_half`, the number of places in their region in less than half of the
#'   redraws; and `borders_return`, the average of `.redraws` over the borders of the
#'   fit.
#' * `plot()`: a map of the places, or with `type = "borders"` of the borders.
#' @seealso [compare_options()] for what each option changes.
#' @export
#' @examples
#' library(sf)
#' nc <- st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE)
#' fit <- geoseam(nc, c(BIR74, SID74), k = 4, min_size = 5, effort = 0.1, seed = 1)
#'
#' settled <- stability(fit, times = 10, seed = 1)
#' settled
#' plot(settled)
#' plot(settled, type = "borders")
#'
#' # the counties that could as well be elsewhere
#' places <- st_as_sf(settled)
#' places[places$.stays < 75, c("NAME", ".region", ".stays", ".runner_up")]
stability <- function(fit, noise = 0.25, times = 50, ..., effort = NULL, seed = NULL, cores = NULL, progress = TRUE) {
  call <- rlang::current_env()
  rlang::check_dots_empty()
  if (!inherits(fit, "geoseam")) stop_geoseam("{.arg fit} must come from {.fn geoseam}.", "input", call)
  problem <- fit$problem
  error <- standard_errors(noise, problem, call)
  times <- check_number(times, "times", call, least = 1)
  if (times != round(times)) stop_geoseam("{.arg times} must be a whole number.", "input", call)
  check_flag(progress, "progress", call)
  took <- fit$took
  if (!is.null(effort)) {
    effort <- check_number(effort, "effort", call, above = 0)
    took <- if (is.null(problem$seconds)) took * effort / problem$effort
    problem$effort <- effort
    problem["seconds"] <- list(NULL)
  }
  if (!is.null(cores)) problem$cores <- check_count(cores, "cores", call)
  seed <- new_seed(seed, call)
  problem$k <- rep(fit$result$k, 2)

  tell_length(times, took)
  if (progress) bar <- cli::cli_progress_bar("Drawing the regions again", total = times)
  labels <- fit$result$labels
  from <- problem$pairs$from
  to <- problem$pairs$to
  held <- matrix(0L, length(labels), fit$result$k) # in how many redraws each place is in each region
  split <- integer(length(from))
  done <- 0L
  for (i in seq_len(times)) {
    one <- problem
    one$seed <- (seed + i) %% 2^53
    one$x <- problem$x + error * matrix(noise_cpp(length(error), one$seed), nrow(error), ncol(error), byrow = TRUE)
    result <- tryCatch(
      suppressMessages(solve_problem(one, call), classes = "geoseam_message_alone"),
      geoseam_error_not_found = function(e) NULL
    )
    if (!is.null(result)) {
      now <- match_regions(labels, result$labels)[result$labels]
      at <- cbind(seq_along(now), now)[!is.na(now), , drop = FALSE]
      held[at] <- held[at] + 1L
      split <- split + (result$labels[from] != result$labels[to])
      done <- done + 1L
    }
    if (progress) cli::cli_progress_update(id = bar)
  }
  if (progress) cli::cli_progress_done(id = bar)
  if (done == 0L) {
    stop_geoseam(c("No division was found in any of the redraws.", "i" = "Raise {.arg effort}, or loosen the limits on size in the fit."), "not_found", call)
  }
  if (done < times) {
    cli::cli_inform(c("!" = "{times - done} of the {times} redraws found no division within the limits, and {cli::qty(times - done)}{?is/are} left out."), class = "geoseam_message_redraws")
  }
  structure(
    list(fit = fit, held = held, split = split, times = done, noise = if (is.numeric(noise) && is.null(dim(noise))) noise, seed = seed),
    class = "geoseam_stability"
  )
}

# The spread of the noise for each value of the places used.
standard_errors <- function(noise, problem, call) {
  x <- problem$x
  if (is.numeric(noise) && is.null(dim(noise))) {
    noise <- check_number(noise, "noise", call, least = 0)
    spread <- apply(x, 2, function(v) sqrt(mean((v - mean(v))^2)))
    return(matrix(noise * spread, nrow(x), ncol(x), byrow = TRUE))
  }
  if (!is.data.frame(noise) && !is.matrix(noise)) {
    stop_geoseam("{.arg noise} must be one number, or a data frame with the standard error of every value.", "input", call)
  }
  error <- as_values(noise, call)
  gone <- setdiff(colnames(x), colnames(error))
  if (length(gone) > 0L) {
    stop_geoseam(c("{.arg noise} has no column for {.field {gone}}.", "i" = "It needs the standard error of each variable, under the variable's name."), "input", call)
  }
  if (nrow(error) != problem$places) {
    stop_geoseam("{.arg noise} has {nrow(error)} row{?s}, and the data {cli::qty(problem$places)}{?has/have} {problem$places}.", "input", call)
  }
  error <- error[problem$used, colnames(x), drop = FALSE]
  bad <- which(rowSums(!is.finite(error) | error < 0) > 0)
  if (length(bad) > 0L) {
    stop_geoseam("The standard errors in {.arg noise} must be 0 or more, and none may be missing. Look at {rows_text(problem$used[bad])}.", "input", call)
  }
  error
}

# How long it will take, if that is more than half a minute. `took` is what one search took, in seconds.
tell_length <- function(times, took) {
  if (is.null(took) || times * took < 30) return(invisible())
  cli::cli_inform(
    c(
      "i" = "Drawing the regions again {times} times takes about {duration(times * took)}.",
      " " = "A smaller {.arg times} or {.arg effort}, or more {.arg cores}, makes it shorter."
    ),
    class = "geoseam_message_length"
  )
}

duration <- function(seconds) {
  if (seconds < 55) return(paste(10 * ceiling(seconds / 10), "seconds"))
  if (seconds < 90) return("a minute")
  if (seconds < 5400) return(paste(round(seconds / 60), "minutes"))
  paste(format(round(seconds / 3600, 1)), "hours")
}

# Percent of redraws in which each place stays, and the region it is in most often otherwise.
settled_places <- function(x) {
  own <- cbind(seq_along(x$fit$result$labels), x$fit$result$labels)
  other <- x$held
  other[own] <- 0L
  second <- max.col(other, ties.method = "first")
  most <- other[cbind(seq_along(second), second)]
  list(stays = 100 * x$held[own] / x$times, runner_up = ifelse(most > 0L, second, NA_integer_), share = 100 * most / x$times)
}

#' @rdname stability
#' @param x A result of `stability()`.
#' @param row.names,optional Not used.
#' @export
augment.geoseam_stability <- function(x, ...) {
  data <- x$fit$data
  new <- c(".stays", ".runner_up", ".runner_up_share")
  if (any(new %in% names(data))) {
    stop_geoseam("The data already has {.field {intersect(new, names(data))}}, where the results go. Rename or drop it before the fit.", "input", rlang::current_env())
  }
  settled <- settled_places(x)
  spread <- function(v) {
    out <- rep(v[NA_integer_], x$fit$problem$places)
    out[x$fit$problem$used] <- v
    out
  }
  with_columns(data, list(
    .region = x$fit$region,
    .stays = spread(settled$stays),
    .runner_up = factor(spread(settled$runner_up), levels = seq_len(x$fit$result$k)),
    .runner_up_share = spread(settled$share)
  ))
}

#' @rdname stability
#' @exportS3Method sf::st_as_sf
st_as_sf.geoseam_stability <- function(x, ...) as_map(augment(x), rlang::current_env())

#' @rdname stability
#' @export
as.data.frame.geoseam_stability <- function(x, row.names = NULL, optional = FALSE, ...) as.data.frame(augment(x))

#' @rdname stability
#' @export
tidy.geoseam_stability <- function(x, ...) {
  problem <- x$fit$problem
  labels <- x$fit$result$labels
  drawn <- labels[problem$pairs$from] != labels[problem$pairs$to]
  shown <- which(drawn | x$split > 0L)
  pairs <- pick_pairs(problem$pairs, shown)
  out <- tibble::tibble(
    .from = problem$used[pairs$from], .to = problem$used[pairs$to],
    .redraws = 100 * x$split[shown] / x$times, .drawn = drawn[shown]
  )
  geometry <- geometry_of(x$fit$data)
  if (is.null(geometry)) return(out)
  out$geometry <- shared_lines(pairs, geometry[problem$used], problem$own_nb)
  sf::st_as_sf(out, sf_column_name = "geometry")
}

# The line each pair of places shares, empty if there is none. Outlines may not meet exactly: places can overlap a little,
# and with neighbours that were given (`loose`) there can be gaps between simplified ones. Then what counts is the outline
# of the first place within 2% of the width of the smaller place from the second.
shared_lines <- function(pairs, geometry, loose) {
  shape <- flat(geometry)
  lines <- rep(list(sf::st_linestring()), length(pairs$from))
  solid <- sf::st_dimension(shape) %in% 2L
  at <- which(solid[pairs$from] & solid[pairs$to])
  if (length(at) > 0L) {
    a <- pairs$from[at]
    b <- pairs$to[at]
    used <- sort(unique(c(a, b)))
    shape <- shape[used] # all pairs in one call: a call for each takes far longer
    a <- match(a, used)
    b <- match(b, used)
    outline <- sf::st_boundary(shape)
    near <- rep(TRUE, length(at))
    if (!loose) {
      over <- sf::st_relate(shape, shape, pattern = "T********")
      near <- paste(a, b) %in% paste(rep(seq_along(over), lengths(over)), unlist(over))
    }
    if (!all(near)) {
      met <- sf::st_intersection(outline, outline)
      pair <- attr(met, "idx")
      found <- match(paste(a, b)[!near], paste(pair[, 1], pair[, 2]))
      lines[at[!near][!is.na(found)]] <- as_lines(met[found[!is.na(found)]])
    }
    if (any(near)) {
      area <- as.numeric(sf::st_area(shape))
      around <- sf::st_buffer(shape[b[near]], 0.02 * sqrt(pmin(area[a[near]], area[b[near]])))
      met <- Map(function(i, j) sf::st_intersection(outline[i], around[j]), a[near], seq_along(around))
      some <- lengths(met) > 0L
      lines[at[near][some]] <- as_lines(do.call(c, met[some]))
    }
  }
  sf::st_sfc(lines, crs = sf::st_crs(geometry))
}

# Each geometry as one line, in as few parts as possible; without its points, and empty if it has nothing else.
as_lines <- function(met) {
  if (length(met) == 0L) return(list())
  out <- rep(list(sf::st_linestring()), length(met))
  long <- which(sf::st_dimension(met) %in% 1L)
  if (length(long) == 0L) return(out)
  parts <- lapply(met[long], function(g) {
    if (inherits(g, "GEOMETRYCOLLECTION")) g <- sf::st_combine(sf::st_cast(sf::st_collection_extract(g, "LINESTRING"), "MULTILINESTRING"))[[1]]
    if (inherits(g, "LINESTRING")) sf::st_multilinestring(list(unclass(g))) else g
  })
  out[long] <- sf::st_line_merge(sf::st_sfc(parts))
  out
}

#' @rdname stability
#' @export
glance.geoseam_stability <- function(x, ...) {
  labels <- x$fit$result$labels
  drawn <- labels[x$fit$problem$pairs$from] != labels[x$fit$problem$pairs$to]
  each <- settled_places(x)$stays
  tibble::tibble(
    times = x$times, stays = mean(each), under_half = sum(each < 50),
    borders_return = if (any(drawn)) 100 * mean(x$split[drawn]) / x$times else NA_real_
  )
}

#' @rdname stability
#' @export
print.geoseam_stability <- function(x, ...) {
  g <- glance(x)
  line <- function(...) cat(..., "\n", sep = "")
  line("<geoseam stability> ", x$fit$result$k, " regions drawn again ", x$times, if (x$times == 1L) " time" else " times")
  line("Noise: ", if (is.null(x$noise)) "the standard errors given" else paste(format(x$noise), "of the spread of each variable"))
  line("Places stay in their region: ", percent(g$stays), " of redraws on average")
  line("In it less than half of the time: ", g$under_half, " of ", length(x$fit$result$labels), " places")
  line("Borders come back: ", percent(g$borders_return), if (!is.na(g$borders_return)) " of redraws on average")
  line("Seed: ", format(x$seed, scientific = FALSE))
  invisible(x)
}

#' @rdname stability
#' @param type What to draw: `"places"`, coloured by how often they stay in their
#'   region, with the borders of the fit; or `"borders"`, darker and wider the more
#'   often they come back, also those that are not in the fit.
#' @export
plot.geoseam_stability <- function(x, type = c("places", "borders"), ...) {
  call <- rlang::current_env()
  type <- rlang::arg_match(type)
  shapes <- geometry_of(x$fit$data)
  if (is.null(shapes)) stop_geoseam("There is nothing to draw: the data has no geometry.", "input", call)
  rlang::check_dots_empty()
  lines <- tidy(x)
  lines <- lines[!sf::st_is_empty(lines), ]
  old <- graphics::par(mar = c(0, 0, 2, 0))
  on.exit(graphics::par(old))
  if (type == "places") {
    steps <- c("under 50%", "50 to 74%", "75 to 89%", "90 to 98%", "99% or more")
    fills <- c("#F3D9B8", "#E3A763", "#9DC3BC", "#4F9793", "#1D5F5E")
    band <- cut(augment(x)$.stays, c(0, 50, 75, 90, 99, 101), steps, right = FALSE)
    plot(shapes, col = ifelse(is.na(band), "grey85", fills[band]), border = "white", lwd = 0.4, main = "Redraws in which a place keeps its region")
    plot(sf::st_geometry(lines)[lines$.drawn], add = TRUE, lwd = 1.8, col = "#1A1A1A")
    graphics::legend("bottomleft", steps, fill = fills, border = NA, bty = "n", cex = 0.8, inset = 0.01)
  } else {
    ink <- function(v) grDevices::gray(0.8 - 0.7 * v / 100)
    wide <- function(v) 0.6 + 4 * v / 100
    plot(shapes, col = "#ECE8DE", border = "white", lwd = 0.4, main = "Redraws with a border here")
    lines <- lines[order(lines$.redraws), ]
    if (nrow(lines) > 0L) plot(sf::st_geometry(lines), add = TRUE, lwd = wide(lines$.redraws), col = ink(lines$.redraws))
    key <- c(25, 50, 75, 100)
    graphics::legend("bottomleft", paste0(key, "%"), lwd = wide(key), col = ink(key), bty = "n", cex = 0.8, inset = 0.01)
  }
  invisible(x)
}
