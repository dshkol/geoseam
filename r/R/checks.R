# Checks of the arguments. Every failure has a class, geoseam_error_<what>, and names the argument.

stop_geoseam <- function(message, class, call, ..., .envir = parent.frame()) {
  cli::cli_abort(message, class = paste0("geoseam_error_", class), call = call, ..., .envir = .envir)
}

check_number <- function(x, arg, call, above = -Inf, least = -Inf) {
  ok <- is.numeric(x) && length(x) == 1L && is.finite(x) && x > above && x >= least
  if (!ok) {
    want <- if (is.finite(above)) paste("above", above) else if (is.finite(least)) paste("of", least, "or more")
    stop_geoseam("{.arg {arg}} must be one number {want}.", "input", call)
  }
  as.double(x)
}

check_count <- function(x, arg, call) {
  x <- check_number(x, arg, call, least = 1)
  if (x != round(x)) stop_geoseam("{.arg {arg}} must be a whole number.", "input", call)
  as.integer(min(x, 1024))
}

check_flag <- function(x, arg, call) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop_geoseam("{.arg {arg}} must be {.code TRUE} or {.code FALSE}.", "input", call)
  }
  x
}

check_k <- function(k, n, call) {
  whole <- is.numeric(k) && length(k) %in% 1:2 && all(is.finite(k)) && all(k == round(k))
  if (!whole) {
    stop_geoseam("{.arg k} must be a whole number of regions, or {.code c(fewest, most)}.", "k", call)
  }
  k <- as.integer(range_of(k))
  if (k[1] > k[2]) {
    stop_geoseam("{.arg k} runs from {k[1]} to {k[2]}: give the fewest first.", "k", call)
  }
  if (k[1] < 1L || k[2] > n) {
    stop_geoseam("{.arg k} must be between 1 and {n}, the number of places, not {k_text(k)}.", "k", call)
  }
  k
}

range_of <- function(k) if (length(k) == 1L) c(k, k) else k
k_text <- function(k) if (k[1] == k[2]) format(k[1]) else paste(k[1], "to", k[2])

check_limit <- function(x, arg, call) {
  if (is.null(x)) NULL else check_number(x, arg, call, least = 0)
}

# Row numbers for a message, the first few of them.
rows_text <- function(rows, most = 6L) {
  shown <- paste(utils::head(rows, most), collapse = ", ")
  more <- length(rows) - most
  paste0(if (length(rows) == 1L) "row " else "rows ", shown, if (more > 0L) paste(" and", more, "more"))
}

# The columns to compare places on, as a plain numeric matrix with one row per place.
as_values <- function(x, call) {
  if (inherits(x, "sf")) x <- sf::st_drop_geometry(x)
  if (is.matrix(x) && !is.data.frame(x)) {
    names <- colnames(x) %||% paste0("x", seq_len(ncol(x)))
    x <- lapply(seq_len(ncol(x)), function(j) x[, j])
    names(x) <- names
  } else if (!is.list(x)) {
    x <- list(x = x)
  }
  x <- as.list(x)
  x <- x[!vapply(x, inherits, NA, what = "sfc")]
  if (length(x) == 0L) {
    stop_geoseam("No variables were given to compare places on.", "input", call)
  }
  usable <- vapply(x, function(v) (is.numeric(v) || is.logical(v)) && is.null(dim(v)) && !inherits(v, "integer64"), NA)
  if (!all(usable)) {
    stop_geoseam(
      c(
        "The variables must be numeric.",
        "x" = "{.field {names(x)[!usable]}} {cli::qty(sum(!usable))}{?is/are} not.",
        "i" = "{.code where(is.numeric)} picks numeric columns."
      ),
      "input", call
    )
  }
  matrix(as.double(unlist(lapply(x, as.vector), use.names = FALSE)), ncol = length(x), dimnames = list(NULL, names(x)))
}

# Each column centred, and given the same spread unless told otherwise. Scaled by the largest value
# first, so that very large and very small numbers survive squaring; constants become exact zeros.
scaled_values <- function(x, standardize) {
  apply_columns <- function(v) {
    if (min(v) == max(v)) return(numeric(length(v)))
    largest <- max(abs(v))
    v <- v / largest
    v <- v - mean(v)
    if (standardize) v / sqrt(mean(v^2)) else v * largest
  }
  matrix(unlist(lapply(seq_len(ncol(x)), function(j) apply_columns(x[, j]))), nrow = nrow(x))
}

# The geometry of the data: that of an sf object, or the only geometry column of another data frame. A data.table keeps
# the old bounding box when rows are taken out, so it is worked out again.
geometry_of <- function(data) {
  if (inherits(data, "sf")) return(sf::st_geometry(data))
  column <- geometry_name(data)
  if (!is.null(column)) sf::st_sfc(data[[column]], recompute_bbox = TRUE)
}

geometry_name <- function(data) {
  if (inherits(data, "sf")) return(attr(data, "sf_column"))
  found <- names(data)[vapply(as.list(data), inherits, NA, what = "sfc")]
  if (length(found) == 1L) found
}

# Positions of the variables. tidyselect warns about a character vector kept in a variable, `geoseam(data, vars)`, which
# is the usual way without the tidyverse. A column of that name comes first, as everywhere in tidyselect.
select_columns <- function(vars, mask, n, call) {
  expr <- rlang::quo_get_expr(vars)
  if (is.symbol(expr) && !as.character(expr) %in% names(mask)) {
    value <- tryCatch(rlang::eval_tidy(vars), error = function(e) NULL)
    if (is.character(value)) vars <- rlang::quo(tidyselect::all_of(!!value))
  }
  tidyselect::eval_select(vars, structure(mask, class = "data.frame", row.names = .set_row_names(n)), error_call = call)
}

# A column given by its name in quotes.
named_column <- function(value, mask, arg, call) {
  if (!rlang::is_string(value)) return(value)
  if (!value %in% names(mask)) stop_geoseam("{.arg {arg}}: there is no column {.field {value}} in the data.", "input", call)
  mask[[value]]
}

is_dt <- function(data) inherits(data, "data.table") && !inherits(data, "sf") && requireNamespace("data.table", quietly = TRUE)

# A data.table is changed in place: sorted after the fit, it would no longer match the regions.
own_copy <- function(data) {
  if (inherits(data, "data.table") && requireNamespace("data.table", quietly = TRUE)) data.table::copy(data) else data
}
