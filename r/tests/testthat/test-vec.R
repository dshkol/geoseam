test_that("geoseam_vec() gives the regions geoseam() gives", {
  nc <- nc_map()
  want <- quick(nc, c(sids, nonwhite), k = 5)$region
  out <- dplyr::mutate(nc, region = geoseam_vec(dplyr::pick(sids, nonwhite), geometry, k = 5, effort = 0.2, seed = 1))
  expect_s3_class(out, "sf")
  expect_identical(out$region, want)
  x <- sf::st_drop_geometry(nc)[c("sids", "nonwhite")]
  expect_identical(geoseam_vec(as.matrix(x), sf::st_geometry(nc), k = 5, effort = 0.2, seed = 1), want)
  expect_identical(geoseam_vec(nc[c("sids", "nonwhite")], sf::st_geometry(nc), k = 5, effort = 0.2, seed = 1), want)
  one <- geoseam_vec(nc$sids, nc$geometry, k = 5, effort = 0.2, seed = 1)
  expect_identical(one, quick(nc, sids, k = 5)$region)
  skip_if_not_installed("spdep")
  nb <- spdep::poly2nb(nc, queen = FALSE)
  expect_identical(geoseam_vec(nc$sids, k = 5, nb = nb, effort = 0.2, seed = 1), one)
})

test_that("geoseam_vec() works within groups", {
  nc <- nc_map()
  nc$east <- sf::st_coordinates(sf::st_centroid(sf::st_geometry(nc)))[, 1] > -79
  withr::local_seed(1)
  out <- nc |>
    dplyr::group_by(east) |>
    dplyr::mutate(region = geoseam_vec(
      dplyr::pick(sids, nonwhite), geometry, k = 3, weight = BIR74, min_size = 2e4,
      compactness = 0.3, seams = seam(BIR74 > 5000, strength = 0.5), effort = 0.2, islands = "link"
    ))
  expect_s3_class(out, "grouped_df")
  expect_s3_class(out, "sf")
  expect_identical(levels(out$region), c("1", "2", "3"))
  sums <- dplyr::summarise(dplyr::group_by(sf::st_drop_geometry(out), east, region), births = sum(BIR74), .groups = "drop")
  expect_identical(nrow(sums), 6L)
  expect_gte(min(sums$births), 2e4)
})

test_that("geoseam_vec() refuses what does not fit together", {
  map <- squares(3, 3)
  expect_error(geoseam_vec(map$a[-1], map$geometry, k = 2), class = "geoseam_error_input")
  expect_error(geoseam_vec(map$a, map$b, k = 2), class = "geoseam_error_input")
  expect_error(geoseam_vec(map$geometry, map$geometry, k = 2), class = "geoseam_error_input")
  expect_error(geoseam_vec(map$a, k = 2), class = "geoseam_error_nb")
  expect_error(geoseam_vec(map$a, NULL, k = 2), class = "geoseam_error_nb")
  expect_error(geoseam_vec(letters[1:9], map$geometry, k = 2), class = "geoseam_error_input")
  expect_identical(geoseam_vec(numeric(), map$geometry[0], k = 2), factor(character()))
})
