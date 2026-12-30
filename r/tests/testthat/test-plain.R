# Without the tidyverse: names in quotes, plain data frames and data.table.

test_that("names in quotes give the same regions as bare names", {
  map <- squares(8, 8)
  map$people <- rep(1:4, 16)
  map$side <- map$col > 4
  bare <- quick(map, c(a, b), k = 4, weight = people, min_size = 20, seams = seam(side, strength = 2))
  quoted <- quick(map, c("a", "b"), k = 4, weight = "people", min_size = 20, seams = seam("side", strength = 2))
  expect_identical(quoted$region, bare$region)
  expect_identical(glance(quoted), glance(bare))

  withr::local_options(lifecycle_verbosity = "warning")
  chosen <- c("a", "b")
  where <- "side"
  mass <- "people"
  expect_no_warning(held <- quick(map, chosen, k = 4, weight = mass, min_size = 20, seams = seam(where, strength = 2)))
  expect_identical(held$region, bare$region)
  expect_identical(colnames(held$problem$marks), "side")
  wrapped <- function(data, columns) quick(data, columns, k = 4, min_size = 0)
  expect_no_warning(inside <- wrapped(map, chosen))
  expect_identical(inside$region, quick(map, c(a, b), k = 4, min_size = 0)$region)
})

test_that("a column goes before a variable of the same name", {
  map <- squares(5, 5)
  a <- "b"
  expect_identical(colnames(quick(map, a, k = 3, min_size = 0)$problem$x), "a")
})

test_that("a name that is not in the data is an error that says so", {
  map <- squares(4, 4)
  gone <- c("a", "zz")
  expect_error(quick(map, gone, k = 3), "zz")
  expect_error(quick(map, a, k = 3, weight = "zz"), "no column.*zz", class = "geoseam_error_input")
  expect_error(quick(map, a, k = 3, seams = seam("zz")), "zz.*no such column", class = "geoseam_error_seam")
})

test_that("a data frame with one geometry column is a map", {
  map <- squares(6, 6)
  plain <- data.frame(a = map$a, b = map$b)
  plain$shape <- sf::st_geometry(map)
  fit <- quick(plain, c("a", "b"), k = 4, min_size = 0)
  expect_identical(fit$region, quick(map, c(a, b), k = 4, min_size = 0)$region)
  expect_s3_class(tidy(fit), "sf")
  expect_identical(attr(tidy(fit), "sf_column"), "shape")
  expect_identical(class(augment(fit)), "data.frame")
  plot_to_nowhere <- function() {
    withr::local_pdf(NULL)
    plot(fit)
  }
  expect_no_error(plot_to_nowhere())

  plain$other <- sf::st_centroid(sf::st_geometry(map))
  expect_error(quick(plain, c("a", "b"), k = 4), "more than one geometry column", class = "geoseam_error_input")
})

test_that("st_as_sf() and as.data.frame() give the data with the regions", {
  map <- squares(6, 6)
  fit <- quick(map, c(a, b), k = 4, min_size = 0)
  expect_identical(sf::st_as_sf(fit), augment(fit))
  frame <- as.data.frame(fit)
  expect_identical(class(frame), "data.frame")
  expect_identical(frame$.region, fit$region)

  bare <- sf::st_drop_geometry(map)
  no_shapes <- quick(bare, c(a, b), k = 4, min_size = 0, nb = Map(setdiff, sharing(map), seq_len(36)))
  expect_error(sf::st_as_sf(no_shapes), "no geometry", class = "geoseam_error_input")

  settled <- stability(fit, times = 3, seed = 1, progress = FALSE)
  expect_identical(sf::st_as_sf(settled), augment(settled))
  expect_true(all(c(".region", ".stays") %in% names(as.data.frame(settled))))
})

test_that("fit$region lines up with the rows, also with places left out", {
  map <- squares(6, 6)
  map$a[5] <- NA
  fit <- quick(map, c("a", "b"), k = 3, min_size = 0, na = "omit", islands = "link")
  expect_length(fit$region, 36)
  expect_identical(which(is.na(fit$region)), 5L)
})

test_that("a data.table goes in and comes out, whole and by group", {
  skip_if_not_installed("data.table")
  map <- squares(6, 8)
  # Run as a user would, outside the package, or data.table takes the table for a plain data frame.
  user <- new.env(parent = globalenv())
  user$map <- map
  user$geoseam <- geoseam
  user$geoseam_vec <- geoseam_vec
  user$augment <- augment
  run <- function(code) eval(substitute(code), user)
  run(DT <- data.table::as.data.table(map))

  fit <- run(geoseam(DT, c("a", "b"), k = 4, min_size = 0, effort = 0.2, seed = 1))
  expect_identical(fit$region, quick(map, c(a, b), k = 4, min_size = 0)$region)
  user$fit <- fit
  expect_s3_class(run(out <- augment(fit)), "data.table")
  expect_no_warning(run(out[, more := 1]))
  expect_s3_class(sf::st_as_sf(fit), "sf")
  expect_false(inherits(sf::st_as_sf(fit), "data.table"))
  expect_identical(class(as.data.frame(fit)), "data.frame")
  expect_false(".region" %in% names(user$DT))

  before <- augment(fit)
  run(moved <- data.table::copy(DT))
  user$again <- run(geoseam(moved, c("a", "b"), k = 4, min_size = 0, effort = 0.2, seed = 1))
  run(data.table::setorder(moved, -col))
  run(moved[, a := 0])
  expect_equal(as.data.frame(run(augment(again)))[c("col", "row", "a", ".region")], as.data.frame(before)[c("col", "row", "a", ".region")])

  run(DT[, region := geoseam_vec(.SD, geometry, k = 4, min_size = 0, effort = 0.2, seed = 1), .SDcols = c("a", "b")])
  expect_identical(user$DT$region, fit$region)
  run(DT[, half := col > 4])
  run(DT[, within := geoseam_vec(.SD, geometry, k = 2, min_size = 0, effort = 0.2, seed = 1), by = half, .SDcols = c("a", "b")])
  left <- map[map$col <= 4, ]
  expect_identical(user$DT$within[map$col <= 4], quick(left, c(a, b), k = 2, min_size = 0)$region)

  part <- run(geoseam(DT[col <= 4], c("a", "b"), k = 2, min_size = 0, effort = 0.2, seed = 1))
  expect_identical(part$region, quick(left, c(a, b), k = 2, min_size = 0)$region)
})
