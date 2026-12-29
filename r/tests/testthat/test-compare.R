test_that("compare_options() leaves out each option in turn", {
  map <- squares(5, 6)
  fit <- quick(map, c(a, b), k = 4, compactness = 0.5, min_size = 4, max_size = 12, seams = list(seam(col > 3), seam(row > 3, never_cross = TRUE)))
  out <- compare_options(fit)
  expect_s3_class(out, "tbl_df")
  expect_identical(out$without, c("nothing", "compactness", "seam col > 3", "seam row > 3", "min_size", "max_size"))
  expect_equal(out$variance_explained[1], glance(fit)$variance_explained)
  expect_identical(out$gain[1], 0)
  expect_identical(out$moved[1], 0)
  expect_true(all(out$moved >= 0 & out$moved <= 100))
  same <- quick(map, c(a, b), k = 4, compactness = 0.5, min_size = 4, seams = list(seam(col > 3), seam(row > 3, never_cross = TRUE)))
  expect_equal(out$variance_explained[6], glance(same)$variance_explained)
  expect_identical(nrow(compare_options(quick(map, a, k = 3, compactness = 0))), 1L)
  expect_identical(compare_options(quick(map, a, k = 3))$without, c("nothing", "compactness")) # also when it is the default
  expect_error(compare_options(map), class = "geoseam_error_input")
})

test_that("moved places are counted after matching regions", {
  expect_equal(geoseam:::moved(c(1, 1, 2, 2), c(2, 2, 1, 1)), 0)
  expect_equal(geoseam:::moved(c(1, 1, 1, 2), c(1, 1, 2, 2)), 25)
})
