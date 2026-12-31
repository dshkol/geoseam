# The work behind geoseam() and geoseam_vec(): from columns, shapes and options to a problem for the core.

# `x` is a numeric matrix, `geometry` an sfc or NULL, `seams` come from evaluate_seams(). Returns the
# problem without missing places, with every pair of neighbours, what a border on it adds to border
# complexity before seams, and which seams it lies on. compare_options() changes one part of it and solves again.
new_problem <- function(x, geometry, k, weight, min_size, max_size, simplicity, compactness, border, seams, nb,
                        corners, islands, na, standardize, effort, seconds, seed, cores, call) {
  n <- nrow(x)
  k <- check_k(k, n, call)
  min_size <- check_limit(min_size, "min_size", call)
  max_size <- check_limit(max_size, "max_size", call)
  if (!is.null(min_size) && !is.null(max_size) && min_size > max_size) {
    stop_geoseam("{.arg min_size} ({min_size}) is above {.arg max_size} ({max_size}).", "input", call)
  }
  simplicity <- check_number(simplicity, "simplicity", call, least = 0)
  compactness <- check_number(compactness, "compactness", call, least = 0)
  effort <- check_number(effort, "effort", call, above = 0)
  if (!is.null(seconds)) seconds <- check_number(seconds, "seconds", call, above = 0)
  cores <- check_count(cores, "cores", call)
  check_flag(standardize, "standardize", call)
  if (check_flag(corners, "corners", call) && !is.null(nb)) {
    stop_geoseam("{.arg corners} says how to work out neighbours from the polygons, and {.arg nb} already gives them. Leave one out.", "nb", call)
  }
  weight <- check_weight(weight, n, call)
  preferred <- !vapply(seams, function(s) s$never_cross, NA)
  if (simplicity == 0 && any(preferred)) {
    stop_geoseam(
      c(
        "{.arg seams} do nothing with {.code simplicity = 0}.",
        "x" = "A seam makes an exception to keeping borders simple, and at 0 they are not kept simple.",
        "i" = "Leave {.arg simplicity} at its default of 0.4 or give another value above 0, or use {.code never_cross = TRUE} to forbid crossing the seam."
      ),
      "seam", call
    )
  }
  used <- complete_places(x, weight, seams, na, call)
  k <- check_k(k, length(used), call)

  all <- geometry
  if (!is.null(geometry)) geometry <- geometry[used]
  m <- length(used)
  at <- locations(geometry)
  if (compactness > 0 && is.null(at)) {
    stop_geoseam("{.arg compactness} needs to know where the places are: {if (is.null(geometry)) 'give their geometry' else 'some have an empty geometry'}.", "input", call)
  }
  if (is.null(nb)) {
    if (is.null(geometry)) {
      stop_geoseam(
        c("Without geometry, {.arg nb} must say which places are neighbours.", "i" = "It takes a list with the row numbers of each place's neighbours."),
        "nb", call
      )
    }
    pairs <- pairs_from_polygons(geometry, corners, call)
  } else {
    pairs <- pairs_from_nb(nb, n, call)
    keep <- pairs$from %in% used & pairs$to %in% used
    pairs <- lapply(pick_pairs(pairs, keep), match, table = used)
  }
  if (islands == "error") {
    check_islands(pairs, used, call, if (is.null(nb) && !corners) function() pairs_from_polygons(geometry, TRUE, call))
  }
  was_apart <- max(pieces(m, pairs)) > 1L

  seams <- lapply(seams, function(s) {
    if (!is.null(s$id)) s$id <- s$id[used]
    s
  })
  marks <- mark_pairs(seams, pairs, geometry, call)
  if (islands == "link") {
    blocked <- rowSums(marks[, !preferred, drop = FALSE]) > 0
    links <- join_islands(pairs, blocked, seams[!preferred], geometry, all, used, call)
    marks <- rbind(marks, mark_pairs(seams, links, geometry, call))
    pairs <- Map(c, pairs, links)
    tell_links(links, pieces(m, pairs), used, any(!preferred))
    sorted <- order(pairs$from, pairs$to)
    pairs <- pick_pairs(pairs, sorted)
    marks <- marks[sorted, , drop = FALSE]
  }
  # a seam that kept pieces of the map apart does something, also when no pair of neighbours is on it
  warn_seams(seams, marks, was_apart & !preferred)
  list(
    x = x[used, , drop = FALSE],
    used = used,
    places = n,
    pairs = pairs,
    own_nb = !is.null(nb),
    border = if (border == "length") border_lengths(pairs, geometry, call) else rep(1, length(pairs$from)),
    marks = marks,
    strength = vapply(seams, function(s) s$strength, 0),
    never_cross = !preferred,
    islands = islands,
    k = k,
    weight = if (is.null(weight)) NULL else weight[used],
    min_size = min_size,
    max_size = max_size,
    simplicity = simplicity,
    compactness = compactness,
    at = at,
    border_unit = border,
    standardize = standardize,
    effort = effort,
    seconds = seconds,
    seed = new_seed(seed, call),
    cores = cores
  )
}

# Says which rows were linked, and which pieces of the map are still apart.
tell_links <- function(links, piece, rows, never) {
  apart <- rows[piece != which.max(tabulate(piece))]
  joined <- paste(rows[links$from], "to", rows[links$to])
  if (length(links$from) == 0L) joined <- character()
  if (length(joined) + length(apart) == 0L) return(invisible())
  side <- if (never) " on the same side of the seams that are never crossed" else ""
  cli::cli_inform(
    c(
      if (length(joined) > 0L) c("i" = "Joined separate pieces of the map to the nearest place{side}, by row: {joined}."),
      if (length(apart) > 0L) c("!" = "Not joined, because every link would cross a seam that is never crossed: {rows_text(apart)}.")
    ),
    class = "geoseam_message_islands"
  )
}

check_weight <- function(weight, n, call) {
  if (is.null(weight)) return(NULL)
  if (!is.numeric(weight) || inherits(weight, "integer64") || !is.null(dim(weight)) || length(weight) != n) {
    stop_geoseam("{.arg weight} must be a numeric column, or one number for each of the {n} places.", "input", call)
  }
  weight <- as.double(weight)
  if (any(weight < 0 | is.infinite(weight), na.rm = TRUE)) {
    bad <- which(weight < 0 | is.infinite(weight))
    stop_geoseam("{.arg weight} must not be negative or infinite. Look at {rows_text(bad)}.", "input", call)
  }
  weight
}

# Without a seed one is drawn from R's own generator, so that set.seed() decides the answer.
new_seed <- function(seed, call) {
  if (is.null(seed)) return(sample.int(.Machine$integer.max, 1L))
  seed <- check_number(seed, "seed", call, least = 0)
  if (seed != round(seed) || seed > 2^53) stop_geoseam("{.arg seed} must be a whole number.", "input", call)
  seed
}

# The rows with nothing missing in the variables, the weight or a seam that is a column.
complete_places <- function(x, weight, seams, na, call) {
  if (any(is.infinite(x))) {
    bad <- colnames(x)[colSums(is.infinite(x)) > 0]
    stop_geoseam("{.field {bad}} {cli::qty(length(bad))}{?has/have} infinite values.", "input", call)
  }
  gaps <- c(
    lapply(seq_len(ncol(x)), function(j) is.na(x[, j])),
    list(if (is.null(weight)) logical(nrow(x)) else is.na(weight)),
    lapply(seams, function(s) if (is.null(s$id)) logical(nrow(x)) else is.na(s$id))
  )
  names(gaps) <- c(colnames(x), "weight", vapply(seams, function(s) s$label, ""))
  gone <- Reduce(`|`, gaps)
  if (!any(gone)) return(seq_len(nrow(x)))
  if (na == "error") {
    columns <- unique(names(gaps)[vapply(gaps, any, NA)])
    stop_geoseam(
      c(
        "Values are missing in {.field {columns}}, in {sum(gone)} row{?s}.",
        "x" = "Look at {rows_text(which(gone))}.",
        "i" = "Fill them, or use {.code na = \"omit\"} to leave those places out."
      ),
      "missing", call
    )
  }
  if (all(gone)) stop_geoseam("Every place has a missing value.", "missing", call)
  which(!gone)
}

# What a border on each pair takes off the score, in points (percent of all variation).
border_prices <- function(problem) {
  total <- sum(problem$border)
  if (problem$simplicity == 0 || total == 0) return(numeric(length(problem$border)))
  strength <- numeric(length(problem$border))
  for (j in which(!problem$never_cross)) {
    strength <- pmax(strength, problem$strength[j] * problem$marks[, j])
  }
  100 * problem$simplicity * problem$border / total * (1 - strength)
}

# The values for the core. With `compactness` the location of each place goes in as further variables, spread so that
# `compactness` points of variation are lost for each percent of sprawl. The core counts in percent of everything it is
# given, which is `total` times the variation of the variables.
core_values <- function(problem) {
  z <- scaled_values(problem$x, problem$standardize)
  at <- if (problem$compactness > 0) scaled_values(problem$at, FALSE)
  if (is.null(at) || all(at == 0)) return(list(values = z, total = 1))
  varies <- any(z != 0)
  if (varies) z <- z / max(abs(z))
  at <- at / max(abs(at))
  spread <- if (varies) sum(z^2) else 1
  list(
    values = cbind(z, at * sqrt(problem$compactness * spread / sum(at^2))),
    total = problem$compactness + varies
  )
}

# What is left inside each region of the variation in the columns of `z`, which are centred, in percent of all of it.
left_inside <- function(z, labels, k) {
  largest <- max(abs(z))
  if (largest == 0) return(rep(NA_real_, k))
  z <- z / largest
  by_region <- function(v) rowsum(v, labels, reorder = TRUE)
  left <- rowSums(by_region(z^2)) - rowSums(by_region(z)^2) / tabulate(labels, k)
  100 * pmax(unname(left), 0) / sum(z^2)
}

solve_problem <- function(problem, call) {
  n <- length(problem$used)
  blocked <- rowSums(problem$marks[, problem$never_cross, drop = FALSE]) > 0
  open <- pick_pairs(problem$pairs, !blocked)
  check_areas(problem, open, call)
  given <- core_values(problem)
  answer <- solve_cpp(
    t(given$values), open$from, open$to, border_prices(problem)[!blocked] / given$total,
    problem$weight %||% numeric(), problem$min_size %||% -Inf, problem$max_size %||% Inf,
    problem$k[1], problem$k[2], problem$seed, problem$effort, problem$seconds %||% 0, problem$cores
  )
  if (answer$status != "ok") {
    head <- switch(answer$status,
      impossible = "No division into {k_text(problem$k)} regions can meet these conditions.",
      not_found = "No division into {k_text(problem$k)} regions was found.",
      "The solver refused the data."
    )
    limits <- c(if (!is.null(problem$min_size)) "min_size", if (!is.null(problem$max_size)) "max_size")
    reason <- answer$reason
    details <- if (answer$status != "not_found") {
      c("x" = "The reason: {reason}.")
    } else if (length(limits) > 0L) {
      c("x" = "The search met none that keeps to the limits on size. There may be none.", "i" = "Raise {.arg effort}, or loosen {.arg {limits}}.")
    } else {
      c("i" = "Raise {.arg effort}.")
    }
    stop_geoseam(c(head, details), answer$status, call)
  }
  labels <- answer$labels + 1L
  cut <- labels[problem$pairs$from] != labels[problem$pairs$to]
  on <- rowSums(problem$marks) > 0
  list(
    labels = labels,
    k = answer$k,
    # NA with variables that do not vary: there is nothing to explain
    variance_explained = 100 - sum(left_inside(scaled_values(problem$x, problem$standardize), labels, answer$k)),
    border_complexity = if (length(cut) > 0L) 100 * sum(problem$border[cut]) / sum(problem$border) else 0,
    sprawl = if (is.null(problem$at)) NA_real_ else sum(left_inside(scaled_values(problem$at, FALSE), labels, answer$k)),
    along_seams = if (ncol(problem$marks) > 0L && any(cut)) 100 * sum(problem$border[cut & on]) / sum(problem$border[cut]) else NA_real_,
    cost = answer$cost * given$total,
    moves = answer$moves
  )
}

# What never_cross leaves of the map: more areas than regions, or one below min_size, is an error, and
# a place on its own is told.
check_areas <- function(problem, open, call) {
  piece <- pieces(length(problem$used), open)
  size <- tabulate(piece)
  held <- if (is.null(problem$weight)) size else as.double(rowsum(problem$weight, piece))
  # "rows 4, 5 (2 places)", for the smallest few
  name <- function(some, most = 3L) {
    some <- some[order(held[some])]
    unit <- if (is.null(problem$weight)) ifelse(held == 1, " place", " places") else rep(" in weight", length(held))
    texts <- vapply(utils::head(some, most), function(i) {
      paste0(rows_text(problem$used[piece == i]), " (", plain(held[i]), unit[i], ")")
    }, "")
    paste0(paste(texts, collapse = "; "), if (length(some) > most) paste("; and", length(some) - most, "more"))
  }
  alone <- problem$used[size[piece] == 1L]
  alone_text <- if (length(alone) > 0L) "{cli::qty(length(alone))}{rows_text(alone)} {?is/are} cut off from every neighbour."
  link <- if (problem$islands == "error") {
    c("i" = "{.code islands = \"link\"} joins a piece to the nearest place on its own side of the seam, if there is one.")
  }
  if (max(piece) > problem$k[2]) {
    stop_geoseam(
      c(
        "{.code never_cross} leaves the map in {max(piece)} separate areas, more than the {problem$k[2]} region{?s} allowed by {.arg k}.",
        "x" = if (length(alone) > 0L) alone_text else "The smallest: {name(seq_along(size))}.",
        "i" = "Every area needs at least one region: raise {.arg k} to {max(piece)} or more, or give the seam a {.arg strength} instead.",
        link
      ),
      "areas", call
    )
  }
  small <- which(held < (problem$min_size %||% 0) * (1 - 5e-10))
  if (length(small) > 0L && max(piece) > 1L) {
    gaps <- problem$places - length(problem$used)
    stop_geoseam(
      c(
        "{.code never_cross} leaves {length(small)} separate piece{?s} of the map below the {.arg min_size} of {plain(problem$min_size)}.",
        "x" = "Too small: {name(small)}.",
        "i" = "Lower {.arg min_size} to {plain(min(held))} or less, leave these rows out, or give the seam a {.arg strength} instead.",
        link,
        if (gaps > 0L) c("i" = "{gaps} place{?s} with missing values {?was/were} left out; filling the values may close the gap.")
      ),
      "impossible", call
    )
  }
  if (length(alone) > 0L && any(problem$never_cross)) {
    cli::cli_inform(c("!" = paste("{.code never_cross}:", alone_text)), class = "geoseam_message_alone")
  }
}

# Names regions below a tenth of the average size, and without a weight those of one place if the average
# is 4 or more, unless min_size was given: any value, also 0, is a decision. A region that is all of a piece cut off by never_cross could not be larger, and is not named.
tell_small <- function(result, problem) {
  if (!is.null(problem$min_size)) return(invisible())
  labels <- result$labels
  places <- tabulate(labels, result$k)
  held <- if (is.null(problem$weight)) places else as.double(rowsum(problem$weight, labels))
  small <- which(held < mean(held) / 10 | (is.null(problem$weight) & held == 1 & mean(held) >= 4))
  if (length(small) > 0L && any(problem$never_cross)) {
    blocked <- rowSums(problem$marks[, problem$never_cross, drop = FALSE]) > 0
    piece <- pieces(length(labels), pick_pairs(problem$pairs, !blocked))
    small <- small[places[small] < tabulate(piece)[piece[match(small, labels)]]]
  }
  if (length(small) == 0L) return(invisible())
  small <- small[order(held[small])]
  shown <- utils::head(small, 3L)
  unit <- if (is.null(problem$weight)) ifelse(held[shown] == 1, " place", " places") else " in weight"
  named <- paste0(shown, " (", vapply(held[shown], plain, ""), unit, ")", collapse = ", ")
  if (length(small) > 3L) named <- paste(named, "and", length(small) - 3L, "more")
  average <- plain(signif(mean(held), 3))
  quarter <- mean(held) / 4
  quarter <- format(if (is.null(problem$weight)) ceiling(quarter) else signif(quarter, 2), scientific = FALSE)
  cli::cli_inform(
    c(
      "!" = "{length(small)} of the {result$k} regions {cli::qty(length(small))}{?is/are} very small, against an average of {average}: {named}.",
      "i" = "Give a {.arg min_size} to prevent that. {.code min_size = {quarter}} is a quarter of the average; {.code min_size = 0} allows small regions without this message."
    ),
    class = "geoseam_message_small"
  )
}

plain <- function(v) format(v, big.mark = ",", scientific = FALSE, trim = TRUE)

region_factor <- function(result, problem) {
  region <- rep(NA_integer_, problem$places)
  region[problem$used] <- result$labels
  factor(region, levels = seq_len(result$k))
}
