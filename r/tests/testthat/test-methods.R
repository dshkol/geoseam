# augment() gives the data back untouched: everything but the new column is identical.
expect_untouched <- function(data, fit = quick(data, a, k = 3)) {
  out <- augment(fit)
  expect_identical(class(out), class(data))
  expect_identical(names(out), c(names(data), ".region"))
  expect_s3_class(out$.region, "factor")
  expect_identical(attr(out, "row.names"), attr(data, "row.names"))
  expect_identical(attr(out, "groups"), attr(data, "groups"))
  expect_identical(attr(out, "sf_column"), attr(data, "sf_column"))
  if (inherits(data, "sf")) {
    expect_identical(sf::st_crs(out), sf::st_crs(data))
    expect_identical(sf::st_agr(out)[names(sf::st_agr(data))], sf::st_agr(data))
  }
  for (column in names(data)) expect_identical(out[[column]], data[[column]])
  invisible(out)
}

test_that("augment() returns sf over a data frame, tibbles and grouped data as they were", {
  map <- squares(4, 5, crs = 32617)
  sf::st_agr(map) <- c(a = "constant", b = "aggregate")
  row.names(map) <- paste0("p", 20:1)
  expect_untouched(map)
  tbl <- sf::st_as_sf(tibble::as_tibble(map))
  expect_s3_class(expect_untouched(tbl), "tbl_df")
  grouped <- dplyr::group_by(tbl, row)
  out <- expect_untouched(grouped)
  expect_s3_class(out, "grouped_df")
  expect_identical(nrow(dplyr::summarise(out, n = dplyr::n())), 4L)
  expect_untouched(dplyr::rowwise(tbl))
})

test_that("a renamed geometry column keeps its name, wherever it stands", {
  map <- squares(4, 5)
  map <- sf::st_set_geometry(map, "where")
  expect_untouched(map)
  expect_identical(attr(tidy(quick(map, a, k = 3)), "sf_column"), "where")
  first <- sf::st_sf(as.data.frame(map)[c("where", "a")], sfc_last = FALSE)
  expect_named(first, c("where", "a"))
  expect_untouched(first)
  two <- map
  two$centre <- sf::st_centroid(sf::st_geometry(map))
  expect_untouched(two)
})

test_that("a plain data frame works with nb and gives a tibble of regions", {
  map <- squares(4, 5)
  plain <- sf::st_drop_geometry(map)
  nb <- lapply(sf::st_intersects(map), as.integer)
  out <- expect_untouched(plain, quick(plain, a, k = 3, nb = nb))
  expect_identical(out$.region, quick(map, a, k = 3)$region)
  regions <- tidy(quick(plain, a, k = 3, nb = nb))
  expect_s3_class(regions, "tbl_df")
  expect_false(inherits(regions, "sf"))
  expect_error(quick(plain, a, k = 3), class = "geoseam_error_nb")
  expect_error(plot(quick(plain, a, k = 3, nb = nb)), class = "geoseam_error_input")
})

test_that("tidy() has one row per region that adds up to the whole", {
  nc <- nc_map()
  fit <- quick(nc, c(sids, nonwhite), k = 6)
  regions <- tidy(fit)
  expect_s3_class(regions, "sf")
  expect_identical(sf::st_crs(regions), sf::st_crs(nc))
  expect_identical(nrow(regions), 6L)
  expect_equal(sum(regions$.variation), 100 - glance(fit)$variance_explained)
  expect_identical(regions$.places, as.vector(table(fit$region)))
  expect_equal(regions$sids, as.vector(tapply(nc$sids, fit$region, mean)))
  expect_equal(sum(sf::st_area(regions)), sum(sf::st_area(nc)))
  expect_identical(levels(regions$.region), as.character(1:6))
})

test_that(".region has levels in order of first appearance", {
  region <- quick(nc_map(), sids, k = 6)$region
  expect_identical(as.character(unique(region)), as.character(1:6))
  expect_identical(levels(region), as.character(1:6))
})

test_that("glance() is one row", {
  fit <- quick(squares(4, 5), a, k = c(2, 4))
  expect_named(glance(fit), c("k", "variance_explained", "borders_cut", "along_seams", "seam_pairs"))
  expect_identical(nrow(glance(fit)), 1L)
  expect_identical(glance(fit)$along_seams, NA_real_)
  expect_identical(nrow(glance(fit)$seam_pairs[[1]]), 0L)
})

test_that("glance() counts the pairs on each seam and those used as borders", {
  data <- squares(4, 6)
  data$side <- data$col > 3
  fit <- quick(data, c(a, b), k = 4, compactness = 0.5, seams = list(seam(side, strength = 2), seam(row > 2)))
  nb <- sf::st_intersects(data)
  pairs <- cbind(rep(seq_along(nb), lengths(nb)), unlist(nb))
  pairs <- pairs[pairs[, 1] < pairs[, 2], ]
  differ <- function(v) v[pairs[, 1]] != v[pairs[, 2]]
  on <- glance(fit)$seam_pairs[[1]]
  expect_identical(on$seam, c("side", "row > 2"))
  expect_identical(on$pairs, c(sum(differ(data$side)), sum(differ(data$row > 2))))
  expect_identical(on$used, c(sum(differ(data$side) & differ(fit$region)), sum(differ(data$row > 2) & differ(fit$region))))
})

test_that("the result goes on through dplyr and ggplot2", {
  nc <- nc_map()
  out <- augment(quick(nc, sids, k = 4))
  sums <- dplyr::summarise(dplyr::group_by(out, .region), births = sum(BIR74))
  expect_s3_class(sums, "sf")
  expect_equal(sums$births, as.vector(tapply(nc$BIR74, out$.region, sum)))
  skip_if_not_installed("ggplot2")
  plot <- ggplot2::ggplot(out) + ggplot2::geom_sf(ggplot2::aes(fill = .region))
  expect_s3_class(ggplot2::ggplot_build(plot)$plot$scales$get_scales("fill"), "ScaleDiscrete")
})

test_that("print, summary and plot work", {
  map <- squares(4, 5)
  fit <- quick(map, c(a, b), k = 3, compactness = 0.2, seams = seam(row > 2, strength = 2), min_size = 2)
  expect_snapshot(fit, transform = function(x) gsub("[0-9.]+", "#", x)) # the wording, not the numbers
  expect_snapshot(summary(fit)$regions$.region)
  expect_output(print(summary(fit)), "Variance explained")
  withr::local_pdf(NULL)
  expect_identical(plot(fit), fit)
})
