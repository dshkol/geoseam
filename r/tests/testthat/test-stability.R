map <- squares(6, 6)
fit <- quick(map, c(a, b), k = 4, min_size = 3)
settled <- function(...) stability(..., seed = 1, progress = FALSE)

test_that("without noise and with the search of the fit repeated enough, nothing moves", {
  map$z <- rep(c(0, 0, 10, 10, 20, 20), 6) # three clear bands
  s <- settled(quick(map, z, k = 3), noise = 0, times = 4)
  expect_equal(glance(s), tibble::tibble(times = 4L, stays = 100, under_half = 0L, borders_return = 100))
  expect_identical(augment(s)$.runner_up, factor(rep(NA, 36), levels = 1:3))
  expect_true(all(tidy(s)$.drawn))
})

test_that("the shares are those of redraws made by hand", {
  s <- settled(fit, noise = 0.5, times = 5)
  x <- fit$problem$x
  spread <- apply(x, 2, function(v) sqrt(mean((v - mean(v))^2)))
  again <- lapply(1:5, function(i) {
    noisy <- sf::st_drop_geometry(map)[c("a", "b")] + rep(0.5 * spread, each = 36) * matrix(geoseam:::noise_cpp(72, 1 + i), ncol = 2, byrow = TRUE)
    regions_of(geoseam(sf::st_set_geometry(noisy, sf::st_geometry(map)), c(a, b), k = 4, min_size = 3, effort = 0.2, seed = 1 + i))
  })
  edges <- tidy(s)
  expect_equal(edges$.redraws, 20 * rowSums(vapply(again, function(r) r[edges$.from] != r[edges$.to], logical(nrow(edges)))))
  expect_identical(edges$.drawn, regions_of(fit)[edges$.from] != regions_of(fit)[edges$.to])
  here <- regions_of(fit)
  matched <- vapply(again, function(r) geoseam:::match_regions(here, r)[r], integer(36))
  expect_equal(augment(s)$.stays, 20 * rowSums(matched == here, na.rm = TRUE))
  places <- augment(s)
  expect_true(all(places$.stays + places$.runner_up_share <= 100 + 1e-9))
  expect_false(any(places$.runner_up == places$.region, na.rm = TRUE))
})

test_that("a seed decides everything, and R's generator is used without one", {
  expect_identical(settled(fit, times = 3)[c("held", "split")], settled(fit, times = 3, cores = 3)[c("held", "split")])
  set.seed(5)
  one <- stability(fit, times = 2, progress = FALSE)
  set.seed(5)
  expect_identical(stability(fit, times = 2, progress = FALSE)$held, one$held)
})

test_that("the data come back untouched, with the lines two places share", {
  gone <- map
  gone$a[8] <- NA
  fit <- quick(gone, c(a, b), k = 4, na = "omit", min_size = 3)
  s <- settled(fit, times = 3)
  out <- augment(s)
  expect_identical(sf::st_drop_geometry(out)[names(sf::st_drop_geometry(gone))], sf::st_drop_geometry(gone))
  expect_identical(which(is.na(out$.stays)), 8L)
  expect_identical(out$.region, fit$region)
  edges <- tidy(s)
  expect_s3_class(edges, "sf")
  expect_equal(as.numeric(sf::st_length(edges)), rep(1, nrow(edges)))
  expect_false(8L %in% c(edges$.from, edges$.to))
  bare <- quick(sf::st_drop_geometry(map), c(a, b), k = 4, nb = sharing(map))
  expect_s3_class(tidy(settled(bare, times = 2)), "tbl_df")
  expect_error(plot(settled(bare, times = 2)), class = "geoseam_error_input")
})

test_that("outlines that overlap, or leave a gap between given neighbours, still have a line", {
  two <- function(from) sf::st_sfc(sf::st_polygon(list(cbind(c(0, 10, 10, 0, 0), c(0, 0, 10, 10, 0)))), sf::st_polygon(list(cbind(c(from, 20, 20, from, from), c(1, 1, 9, 9, 1)))))
  pair <- list(from = 1L, to = 2L)
  expect_equal(sf::st_length(geoseam:::shared_lines(pair, two(10), FALSE)), 8)
  expect_equal(sf::st_length(geoseam:::shared_lines(pair, two(9.9), FALSE)), 8, tolerance = 0.05)
  expect_equal(sf::st_length(geoseam:::shared_lines(pair, two(10.1), TRUE)), 8, tolerance = 0.05)
  expect_true(sf::st_is_empty(geoseam:::shared_lines(pair, two(12), TRUE)))
  expect_true(sf::st_is_empty(geoseam:::shared_lines(list(from = 1L, to = 8L), sf::st_geometry(squares(6, 6)), FALSE))) # a corner
})

test_that("many pairs at once give the lines of each pair on its own, in the same order", {
  box <- function(x, y, w = 1) sf::st_polygon(list(cbind(x + c(0, w, w, 0, 0), y + c(0, 0, 1, 1, 0))))
  shape <- sf::st_sfc(box(0, 0), box(1, 0), box(1, 1), box(0, 1, 1.01), sf::st_point(c(5, 5)), crs = 3005) # 4 overlaps 3
  pairs <- list(from = c(4L, 1L, 3L, 1L, 2L, 1L), to = c(3L, 5L, 1L, 2L, 3L, 4L))
  for (loose in c(FALSE, TRUE)) {
    each <- lapply(1:6, function(i) geoseam:::shared_lines(list(from = pairs$from[i], to = pairs$to[i]), shape, loose))
    expect_identical(geoseam:::shared_lines(pairs, shape, loose), do.call(c, each))
  }
  lines <- geoseam:::shared_lines(pairs, shape, FALSE)
  expect_identical(sf::st_is_empty(lines), c(FALSE, TRUE, TRUE, FALSE, FALSE, FALSE)) # a point, and a corner
  expect_equal(as.numeric(sf::st_length(lines))[4:6], c(1, 1, 1))
})

test_that("noise can be the standard error of every value", {
  error <- data.frame(b = rep(0, 36), a = rep(0, 36), other = "x")
  expect_equal(glance(settled(fit, noise = error[c("b", "a")], times = 2)), glance(settled(fit, noise = 0, times = 2)))
  error$a <- 0.5 * sqrt(mean((map$a - mean(map$a))^2))
  error$b <- 0.5 * sqrt(mean((map$b - mean(map$b))^2))
  expect_identical(settled(fit, noise = error[c("b", "a")], times = 3)$held, settled(fit, noise = 0.5, times = 3)$held)
  expect_error(settled(fit, noise = error["a"]), "b", class = "geoseam_error_input")
  expect_error(settled(fit, noise = error[1:5, c("a", "b")]), class = "geoseam_error_input")
  error$a[3] <- -1
  expect_error(settled(fit, noise = error[c("a", "b")]), "row 3", class = "geoseam_error_input")
})

test_that("it says beforehand how long it will take, and not when that is short", {
  slow <- fit
  slow$took <- 3
  expect_message(geoseam:::tell_length(50, 3.6), "3 minutes", class = "geoseam_message_length")
  expect_message(geoseam:::tell_length(50, 1), "50 seconds", class = "geoseam_message_length")
  expect_message(geoseam:::tell_length(100, 100), "2.8 hours", class = "geoseam_message_length")
  expect_silent(geoseam:::tell_length(50, 0.5))
  expect_message(settled(slow, times = 11), class = "geoseam_message_length")
  expect_silent(settled(slow, times = 11, effort = 0.02)) # a tenth of the effort of the fit
  expect_silent(settled(fit, times = 2))
})

test_that("redraws without a division are left out, and all of them failing is an error", {
  local_mocked_bindings(solve_problem = local({
    made <- solve_problem
    i <- 0
    function(problem, call) {
      i <<- i + 1
      if (i == 2) stop_geoseam("none", "not_found", call)
      made(problem, call)
    }
  }))
  expect_message(s <- settled(fit, times = 3), "1 of the 3", class = "geoseam_message_redraws")
  expect_identical(s$times, 2L)
  local_mocked_bindings(solve_problem = function(problem, call) stop_geoseam("none", "not_found", call))
  expect_error(settled(fit, times = 2), class = "geoseam_error_not_found")
})

test_that("wrong arguments are named", {
  expect_error(stability(map), class = "geoseam_error_input")
  expect_error(stability(fit, noise = -1), "noise", class = "geoseam_error_input")
  expect_error(stability(fit, noise = "a"), "noise", class = "geoseam_error_input")
  expect_error(stability(fit, times = 0), "times", class = "geoseam_error_input")
  expect_error(stability(fit, times = 2.5), "times", class = "geoseam_error_input")
  expect_error(stability(fit, progress = NA), "progress", class = "geoseam_error_input")
  named <- map
  named$.stays <- 1
  expect_error(augment(settled(quick(named, a, k = 3), times = 1)), ".stays", class = "geoseam_error_input")
})

test_that("it prints and draws", {
  s <- settled(fit, times = 2)
  expect_output(print(s), "4 regions drawn again 2 times")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_identical(plot(s), s)
  expect_identical(plot(s, type = "borders"), s)
  expect_error(plot(s, type = "roads"))
})
