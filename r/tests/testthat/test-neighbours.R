test_that("places that touch at a corner are neighbours only if asked", {
  data <- squares(3, 3)
  count <- function(...) length(quick(..., a, k = 2)$problem$pairs$from)
  expect_identical(count(data), 12L)
  expect_identical(count(data, corners = TRUE), 20L)
  over <- sf::st_buffer(data, 0.01) # overlapping, as in careless data: every pair that touched now shares an area
  expect_identical(count(over), 20L)
  apart <- data[c(1, 5), ]
  expect_error(quick(apart, a, k = 1), "touch at a corner.*corners = TRUE", class = "geoseam_error_islands")
  expect_identical(glance(quick(apart, a, k = 1, corners = TRUE))$k, 1L)
  told <- tryCatch(quick(data[c(1, 3), ], a, k = 1), error = conditionMessage)
  expect_no_match(told, "corners")
  expect_error(quick(data, a, k = 2, nb = sharing(data), corners = TRUE), "already gives them", class = "geoseam_error_nb")
})

test_that("a piece that touches several places is linked to the first", {
  data <- squares(3, 3)[c(1, 5, 3, 7, 9), ] # a square in the middle, and one at each of its corners
  pairs <- suppressMessages(quick(data, a, k = 2, islands = "link"))$problem$pairs
  expect_identical(pairs, list(from = c(1L, 2L, 2L, 2L), to = c(2L, 3L, 4L, 5L)))
})

test_that("nb takes spdep, sfdep, lists and list columns", {
  nc <- nc_map()
  want <- regions_of(quick(nc, sids, k = 5))
  neighbours <- sharing(nc) # each place among its own neighbours does no harm
  expect_identical(regions_of(quick(nc, sids, k = 5, nb = neighbours)), want)
  nc$near <- neighbours
  expect_identical(regions_of(quick(nc, sids, k = 5, nb = near)), want)
  skip_if_not_installed("spdep")
  nb <- spdep::poly2nb(nc, queen = FALSE)
  expect_identical(regions_of(quick(nc, sids, k = 5, nb = nb)), want)
  skip_if_not_installed("sfdep")
  tbl <- dplyr::mutate(nc, nb = sfdep::st_contiguity(geometry, queen = FALSE))
  expect_identical(regions_of(quick(tbl, sids, k = 5, nb = nb)), want)
})

test_that("nb that cannot be right is refused", {
  map <- squares(3, 3)
  for (nb in list(1:9, list(1, 2), as.list(2:10), rep(list(1.5), 9), rep(list("a"), 9), data.frame(a = 1:9))) {
    expect_error(quick(map, a, k = 2, nb = nb), class = "geoseam_error_nb")
  }
})

test_that("points need nb", {
  points <- sf::st_centroid(sf::st_geometry(squares(3, 3)))
  map <- sf::st_sf(a = 1:9, geometry = points)
  expect_error(quick(map, a, k = 2), class = "geoseam_error_nb")
  nb <- sharing(squares(3, 3))
  expect_identical(glance(quick(map, a, k = 2, nb = nb))$k, 2L)
})

test_that("islands are an error that names the rows, or linked to the nearest place", {
  map <- squares(3, 6)
  map <- map[map$col != 4, ] # columns 1 to 3 and 5 to 6 are apart
  expect_error(quick(map, a, k = 3), "2 separate pieces.*rows 4, 5, 9", class = "geoseam_error_islands")
  expect_message(fit <- quick(map, a, k = 1, islands = "link"), class = "geoseam_message_islands")
  pairs <- fit$problem$pairs
  over <- map$col[pairs$from] <= 3 & map$col[pairs$to] >= 5
  expect_identical(sum(over), 1L)
  expect_identical(sort(c(map$col[pairs$from[over]], map$col[pairs$to[over]])), c(3L, 5L))
  plain <- sf::st_drop_geometry(map)
  nb <- sharing(map)
  expect_error(quick(plain, a, k = 3, nb = nb, islands = "link"), class = "geoseam_error_islands")
})

test_that("many pieces and empty shapes are handled", {
  map <- squares(3, 9)
  map <- map[map$col %% 2 == 1, ]
  expect_message(fit <- quick(map, a, k = 2, islands = "link"), class = "geoseam_message_islands")
  expect_identical(glance(fit)$k, 2L)
  sf::st_geometry(map)[4] <- sf::st_polygon()
  expect_error(quick(map, a, k = 2, islands = "link"), "row 4.*empty", class = "geoseam_error_islands")
})

test_that("s2 on or off makes no difference to regions, lengths, links or seams", {
  nc <- nc_map()
  apart <- nc[-c(18, 19, 26, 27), ]
  road <- sf::st_as_sf(line(c(-84, 35.4), c(-76, 35.9), crs = sf::st_crs(nc)))
  blocks <- sf::st_make_grid(sf::st_transform(nc, 32119), n = c(3, 1))
  run <- function() {
    list(
      geoseam(nc, sids, k = 5, compactness = 0.3, border = "length", seams = list(seam(road), seam(blocks)), effort = 0.2, seed = 1)$problem,
      suppressMessages(geoseam(apart, sids, k = 5, islands = "link", effort = 0.2, seed = 1))[c("region", "problem")]
    )
  }
  old <- suppressMessages(sf::sf_use_s2(TRUE))
  withr::defer(suppressMessages(sf::sf_use_s2(old)))
  on <- run()
  suppressMessages(sf::sf_use_s2(FALSE))
  off <- run()
  expect_equal(on, off)
  expect_false(sf::sf_use_s2())
  suppressMessages(expect_s3_class(tidy(quick(nc, sids, k = 3)), "sf"))
})

test_that("border = 'length' weighs borders by what neighbours share", {
  map <- squares(2, 2)
  sf::st_geometry(map)[1:2] <- list(sf::st_polygon(list(rbind(c(0, 0), c(1.5, 0), c(1.5, 1), c(0, 1), c(0, 0)))), sf::st_polygon(list(rbind(c(1.5, 0), c(2, 0), c(2, 1), c(1.5, 1), c(1.5, 0)))))
  problem <- quick(map, a, k = 2, border = "length")$problem
  expect_equal(problem$pairs, list(from = c(1L, 1L, 1L, 2L, 3L), to = c(2L, 3L, 4L, 4L, 4L)))
  expect_equal(problem$border, c(1, 1, 0.5, 0.5, 1))
  nc <- nc_map()
  metres <- sum(quick(nc, sids, k = 2, border = "length")$problem$border)
  flat <- sum(quick(sf::st_transform(nc, 32119), sids, k = 2, border = "length")$problem$border)
  expect_equal(metres, flat, tolerance = 0.005)
  expect_error(quick(sf::st_drop_geometry(map), a, k = 2, border = "length", nb = list(2, 3, 4, 1)), class = "geoseam_error_input")
})
