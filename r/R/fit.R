# The work behind geoseam() and geoseam_vec(): from columns, shapes and options to a problem for the core.

# `x` is a numeric matrix, `geometry` an sfc or NULL, `seams` come from evaluate_seams(). Returns the
# problem without missing places, with every pair of neighbours, what a border on it costs before
# seams, and which seams it lies on. compare_options() changes one part of it and solves again.
new_problem <- function(x, geometry, k, weight, min_size, max_size, compactness, border, seams, nb,
                        islands, na, standardize, effort, seconds, seed, call) {
  n <- nrow(x)
  k <- check_k(k, n, call)
  min_size <- check_limit(min_size, "min_size", call)
  max_size <- check_limit(max_size, "max_size", call)
  if (!is.null(min_size) && !is.null(max_size) && min_size > max_size) {
    stop_geoseam("{.arg min_size} ({min_size}) is above {.arg max_size} ({max_size}).", "input", call)
  }
  compactness <- check_number(compactness, "compactness", call, least = 0)
  effort <- check_number(effort, "effort", call, above = 0)
  if (!is.null(seconds)) seconds <- check_number(seconds, "seconds", call, above = 0)
  check_flag(standardize, "standardize", call)
  weight <- check_weight(weight, n, call)
  priced <- !vapply(seams, function(s) s$never_cross, NA)
  if (compactness == 0 && any(priced)) {
    stop_geoseam(
      c(
        "{.arg seams} need {.arg compactness} above 0.",
        "x" = "A seam makes some borders cheaper than others, and with {.code compactness = 0} all borders are free already.",
        "i" = "Try {.code compactness = 0.4}, or {.code never_cross = TRUE} to forbid crossing the seam."
      ),
      "seam", call
    )
  }
  used <- complete_places(x, weight, seams, na, call)
  k <- check_k(k, length(used), call)

  if (!is.null(geometry)) geometry <- geometry[used]
  m <- length(used)
  if (is.null(nb)) {
    if (is.null(geometry)) {
      stop_geoseam(
        c("Without geometry, {.arg nb} must say which places are neighbours.", "i" = "It takes a list with the row numbers of each place's neighbours."),
        "nb", call
      )
    }
    pairs <- pairs_from_polygons(geometry, call)
  } else {
    pairs <- pairs_from_nb(nb, n, call)
    keep <- pairs$from %in% used & pairs$to %in% used
    pairs <- lapply(pick_pairs(pairs, keep), match, table = used)
  }
  joined <- join_islands(pairs, geometry, islands, used, call)
  pairs <- joined$pairs

  seams <- lapply(seams, function(s) {
    if (!is.null(s$id)) s$id <- s$id[used]
    s
  })
  marks <- mark_pairs(seams, pairs, geometry, call)
  tell_links(joined$links, rowSums(marks[, !priced, drop = FALSE]) > 0)
  list(
    x = x[used, , drop = FALSE],
    used = used,
    places = n,
    pairs = pairs,
    border = if (border == "length") border_lengths(pairs, geometry, call) else rep(1, length(pairs$from)),
    marks = marks,
    strength = vapply(seams, function(s) s$strength, 0),
    never_cross = !priced,
    k = k,
    weight = if (is.null(weight)) NULL else weight[used],
    min_size = min_size,
    max_size = max_size,
    compactness = compactness,
    border_unit = border,
    standardize = standardize,
    effort = effort,
    seconds = seconds,
    seed = new_seed(seed, call)
  )
}

# Links that join islands, and those among them that a never_cross seam takes away again.
tell_links <- function(links, blocked) {
  blocked <- links[blocked[seq_along(links)] & links != ""]
  kept <- setdiff(links, c(blocked, ""))
  if (length(kept) + length(blocked) == 0L) return(invisible())
  cli::cli_inform(
    c(
      if (length(kept) > 0L) c("i" = "Joined separate pieces of the map to the nearest place, by row: {kept}."),
      if (length(blocked) > 0L) c("!" = "Not joined, because a seam that is never crossed lies between them: {blocked}.")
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

# Points (percent of all variation) that a border on each pair costs.
border_prices <- function(problem) {
  total <- sum(problem$border)
  if (problem$compactness == 0 || total == 0) return(numeric(length(problem$border)))
  strength <- numeric(length(problem$border))
  for (j in which(!problem$never_cross)) {
    strength <- pmax(strength, problem$strength[j] * problem$marks[, j])
  }
  100 * problem$compactness * problem$border / total * (1 - strength)
}

solve_problem <- function(problem, call) {
  n <- length(problem$used)
  blocked <- rowSums(problem$marks[, problem$never_cross, drop = FALSE]) > 0
  open <- pick_pairs(problem$pairs, !blocked)
  if (any(blocked)) check_areas(problem, open, call)
  answer <- solve_cpp(
    t(scaled_values(problem$x, problem$standardize)), open$from, open$to, border_prices(problem)[!blocked],
    problem$weight %||% numeric(), problem$min_size %||% -Inf, problem$max_size %||% Inf,
    problem$k[1], problem$k[2], problem$seed, problem$effort, problem$seconds %||% 0
  )
  if (answer$status != "ok") {
    head <- switch(answer$status,
      impossible = "No division into {k_text(problem$k)} regions can meet these conditions.",
      not_found = "No division into {k_text(problem$k)} regions was found.",
      "The solver refused the data."
    )
    reason <- answer$reason
    hint <- if (answer$status == "not_found") c("i" = "Raise {.arg effort}, or loosen {.arg min_size} and {.arg max_size}.")
    stop_geoseam(c(head, "x" = "The reason: {reason}.", hint), answer$status, call)
  }
  labels <- answer$labels + 1L
  cut <- labels[problem$pairs$from] != labels[problem$pairs$to]
  on <- rowSums(problem$marks) > 0
  list(
    labels = labels,
    k = answer$k,
    # with variables that do not vary there is nothing to explain
    variance_explained = if (all(scaled_values(problem$x, problem$standardize) == 0)) NA_real_ else 100 - answer$variation,
    borders_cut = if (length(cut) > 0L) 100 * sum(problem$border[cut]) / sum(problem$border) else 0,
    along_seams = if (ncol(problem$marks) > 0L && any(cut)) 100 * sum(problem$border[cut & on]) / sum(problem$border[cut]) else NA_real_,
    cost = answer$cost,
    moves = answer$moves
  )
}

# What never_cross leaves of the map: more areas than regions is an error, a place on its own is told.
check_areas <- function(problem, open, call) {
  piece <- pieces(length(problem$used), open)
  size <- tabulate(piece)
  alone <- problem$used[size[piece] == 1L]
  alone_text <- if (length(alone) > 0L) "{cli::qty(length(alone))}{rows_text(alone)} {?is/are} cut off from every neighbour."
  if (max(piece) > problem$k[2]) {
    stop_geoseam(
      c(
        "{.code never_cross} leaves the map in {max(piece)} separate areas, more than the {problem$k[2]} region{?s} allowed by {.arg k}.",
        "i" = "Every area needs at least one region: raise {.arg k} to {max(piece)} or more, or give the seam a {.arg strength} instead.",
        if (length(alone) > 0L) c("x" = alone_text)
      ),
      "areas", call
    )
  }
  if (length(alone) > 0L) {
    cli::cli_inform(c("!" = paste("{.code never_cross}:", alone_text)), class = "geoseam_message_alone")
  }
}

region_factor <- function(result, problem) {
  region <- rep(NA_integer_, problem$places)
  region[problem$used] <- result$labels
  factor(region, levels = seq_len(result$k))
}
