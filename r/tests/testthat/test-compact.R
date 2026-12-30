test_that("compactness draws regions together, and sprawl is what the documentation says", {
  nc <- sf::st_transform(nc_map(), 32119)
  at <- sf::st_coordinates(sf::st_centroid(sf::st_geometry(nc)))
  sprawl <- function(region) {
    left <- vapply(split.data.frame(at, region), function(v) sum(scale(v, scale = FALSE)^2), 0)
    100 * sum(left) / sum(scale(at, scale = FALSE)^2)
  }
  fits <- lapply(c(0, 2, 50), function(v) quick(nc, c(sids, nonwhite), k = 6, compactness = v))
  got <- vapply(fits, function(fit) glance(fit)$sprawl, 0)
  expect_equal(got, vapply(fits, function(fit) sprawl(fit$region), 0))
  expect_true(all(diff(got) < 0))
  for (fit in fits) {
    one <- glance(fit)
    p <- fit$problem
    expect_equal(fit$result$cost, 100 - one$variance_explained + 0.4 * one$border_complexity + p$compactness * one$sprawl)
  }
  expect_equal(glance(quick(nc, sids, k = 1))$sprawl, 100)
  # in degrees nearly the same
  degrees <- quick(sf::st_transform(nc, 4326), c(sids, nonwhite), k = 6, compactness = 2)
  expect_equal(glance(degrees)$sprawl, got[2], tolerance = 0.02)
  # variables that do not vary leave only the shape to go by
  nc$same <- 1
  alone <- quick(nc, same, k = 6, compactness = 1, simplicity = 0)
  expect_identical(glance(alone)$variance_explained, NA_real_)
  expect_lte(glance(alone)$sprawl, got[3] + 1e-9)
})

test_that("compactness is an option like the others", {
  map <- squares(5, 6)
  fit <- quick(map, c(a, b), k = 4, compactness = 1)
  expect_identical(compare_options(fit)$without, c("nothing", "simplicity", "compactness"))
  expect_equal(compare_options(fit)$sprawl[1], glance(fit)$sprawl)
  expect_identical(
    as.integer(geoseam_vec(sf::st_drop_geometry(map)[c("a", "b")], map$geometry, k = 4, compactness = 1, effort = 0.2, seed = 1)),
    as.integer(fit$region)
  )
  expect_s3_class(stability(fit, times = 2, seed = 1, progress = FALSE), "geoseam_stability")
  expect_error(quick(map, a, k = 3, compactness = -1), class = "geoseam_error_input")
})

test_that("compactness needs to know where the places are", {
  map <- squares(3, 3)
  ring <- as.list(c(2:9, 1))
  plain <- sf::st_drop_geometry(map)
  expect_identical(glance(quick(plain, a, k = 2, nb = ring))$sprawl, NA_real_)
  expect_error(quick(plain, a, k = 2, nb = ring, compactness = 1), "give their geometry", class = "geoseam_error_input")
  map$geometry[5] <- sf::st_polygon()
  expect_error(quick(map, a, k = 2, nb = ring, compactness = 1), "empty geometry", class = "geoseam_error_input")
})
