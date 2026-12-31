test_that("answers are connected, have k regions, and report their real score", {
  nc <- nc_map()
  nb <- sharing(nc)
  for (k in list(1, 7, c(3, 9), 100)) {
    fit <- quick(nc, c(sids, nonwhite), k = k, simplicity = 0.3)
    region <- regions_of(fit)
    found <- length(unique(region))
    expect_gte(found, min(k))
    expect_lte(found, max(k))
    expect_true(connected(region, nb))

    x <- scale(sf::st_drop_geometry(nc)[c("sids", "nonwhite")])
    left <- sum(vapply(split.data.frame(x, region), function(v) sum(scale(v, scale = FALSE)^2), 0))
    pairs <- cbind(rep(1:100, lengths(nb)), unlist(nb))
    pairs <- pairs[pairs[, 1] < pairs[, 2], ]
    cut <- 100 * mean(region[pairs[, 1]] != region[pairs[, 2]])
    expect_equal(glance(fit)$variance_explained, 100 - 100 * left / sum(x^2))
    expect_equal(glance(fit)$border_complexity, cut)
    expect_equal(fit$result$cost, 100 * left / sum(x^2) + 0.3 * cut)
  }
})

test_that("limits hold, in places and in the units of weight", {
  nc <- nc_map()
  size <- table(quick(nc, sids, k = 6, min_size = 12, max_size = 22)$region)
  expect_gte(min(size), 12)
  expect_lte(max(size), 22)
  fit <- quick(nc, sids, k = c(4, 8), weight = BIR74, min_size = 30000)
  births <- tapply(nc$BIR74, fit$region, sum)
  expect_gte(min(births), 30000)
  expect_equal(tidy(fit)$.size, as.vector(births))
  expect_equal(regions_of(quick(nc, sids, k = 5, weight = BIR74 * 2, max_size = 2e5)), regions_of(quick(nc, sids, k = 5, weight = .data$BIR74, max_size = 1e5)))
  expect_error(quick(nc, sids, k = 3, min_size = 50), class = "geoseam_error_impossible")
  expect_error(quick(nc, sids, k = 3, min_size = 5, max_size = 2), class = "geoseam_error_input")
  expect_error(quick(nc, sids, k = 3, weight = -BIR74), class = "geoseam_error_input")
  expect_error(quick(nc, sids, k = 3, weight = 1:3), class = "geoseam_error_input")
})

test_that("variables are chosen the tidyselect way, and geometry never is one", {
  nc <- nc_map()
  want <- regions_of(quick(nc, c(sids, nonwhite), k = 5))
  chosen <- c("sids", "nonwhite")
  at <- match(chosen, names(nc))
  expect_identical(regions_of(quick(nc, dplyr::all_of(chosen), k = 5)), want)
  expect_identical(regions_of(quick(nc, all_of(chosen), k = 5)), want)
  expect_identical(regions_of(quick(nc, chosen[1:2] |> all_of(), k = 5)), want)
  expect_identical(regions_of(quick(nc, !!at, k = 5)), want)
  small <- nc[c("sids", "nonwhite")]
  expect_identical(regions_of(quick(small, everything(), k = 5)), want)
  expect_identical(regions_of(quick(small, where(is.numeric), k = 5)), want)
  expect_named(tidy(quick(nc, c(rate = sids, starts_with("BIR")), k = 3)), c(".region", ".places", ".size", ".variation", "rate", "BIR74", "BIR79", "geometry"))
  expect_error(quick(small, geometry, k = 5), class = "geoseam_error_input")
  expect_error(quick(nc, NAME, k = 5), "NAME", class = "geoseam_error_input")
  expect_error(quick(nc, nosuch, k = 5), "nosuch")
})

test_that("position counts columns as the user sees them, geometry included", {
  map <- squares(4, 4)
  map <- sf::st_sf(as.data.frame(map)[c("geometry", "a", "b")], sfc_last = FALSE)
  expect_named(map, c("geometry", "a", "b"))
  expect_identical(colnames(quick(map, 2, k = 2)$problem$x), "a")
  expect_identical(colnames(quick(map, -1, k = 2)$problem$x), c("a", "b"))
})

test_that("bad numbers of regions are refused", {
  map <- squares(3, 3)
  for (k in list(0, 10, 2.5, "3", NA, c(4, 2), 1:3)) expect_error(quick(map, a, k = k), class = "geoseam_error_k")
  expect_error(quick(map, a), "k")
  expect_error(geoseam(map, a, 3, 5))
  expect_error(geoseam(map, a, 3, efort = 5))
})

test_that("the same seed gives the same regions, and set.seed() decides without one", {
  nc <- nc_map()
  want <- regions_of(quick(nc, sids, k = 6))
  for (i in 1:9) expect_identical(regions_of(quick(nc, sids, k = 6)), want)

  withr::local_seed(4)
  first <- geoseam(nc, sids, k = 6, effort = 0.2)
  set.seed(4)
  again <- geoseam(nc, sids, k = 6, effort = 0.2)
  other <- geoseam(nc, sids, k = 6, effort = 0.2)
  expect_identical(first$region, again$region)
  expect_false(first$problem$seed == other$problem$seed)

  before <- .Random.seed
  quick(nc, sids, k = 6)
  expect_identical(.Random.seed, before)
})

test_that("R's generator is left alone when it has never been used", {
  withr::local_preserve_seed()
  rm(".Random.seed", envir = globalenv())
  quick(squares(4, 4), a, k = 3)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("a search by the clock stops on time", {
  took <- system.time(fit <- geoseam(squares(10, 10), c(a, b), k = 5, seconds = 0.5))[["elapsed"]]
  expect_gt(took, 0.4)
  expect_lt(took, 2)
  expect_equal(glance(fit)$k, 5L)
})

test_that("a search can be interrupted", {
  skip_on_os("windows")
  skip_on_cran() # needs a signal from outside at the right moment
  # A script that starts R in the background can make it ignore the signal. A shell started from here then ignores it too.
  heard <- suppressWarnings(system("kill -INT $$; echo ignored", intern = TRUE))
  skip_if("ignored" %in% heard, "interrupts are ignored in this session")
  map <- squares(20, 20)
  system(paste0("(sleep 0.5; kill -INT ", Sys.getpid(), ") &"))
  took <- system.time(got <- tryCatch(geoseam(map, a, k = 5, effort = 10), interrupt = function(e) "stopped"))[["elapsed"]]
  expect_identical(got, "stopped")
  expect_lt(took, 3)
})

test_that("missing values are an error that names them, or left out", {
  nc <- nc_map()
  nc$sids[c(3, 40)] <- NA
  nc$BIR74[7] <- NaN
  expect_error(quick(nc, c(sids, BIR74), k = 4), "sids.*BIR74.*3 rows", class = "geoseam_error_missing")
  fit <- quick(nc, c(sids, BIR74), k = 4, na = "omit", islands = "link")
  expect_identical(which(is.na(fit$region)), c(3L, 7L, 40L))
  expect_identical(augment(fit)[names(nc)], nc)
  expect_equal(sum(tidy(fit)$.places), 97)
  expect_error(quick(nc, nonwhite, k = 4, weight = BIR74), "weight", class = "geoseam_error_missing")
  nc$sids[1] <- Inf
  expect_error(quick(nc, sids, k = 4, na = "omit"), "infinite", class = "geoseam_error_input")
})

test_that("constant and extreme values do no harm", {
  map <- squares(4, 5)
  map$same <- 0.1
  map$huge <- map$a * 1e160
  map$tiny <- map$a * 1e-170
  want <- regions_of(quick(map, a, k = 3))
  expect_identical(regions_of(quick(map, c(a, same), k = 3)), want)
  expect_identical(regions_of(quick(map, huge, k = 3)), want)
  expect_identical(regions_of(quick(map, tiny, k = 3)), want)
  expect_identical(glance(quick(map, same, k = 3))$variance_explained, NA_real_)
  expect_identical(tidy(quick(map, same, k = 3))$.variation, rep(NA_real_, 3))
})

test_that("a .region column in the data is not written over", {
  map <- augment(quick(squares(3, 3), a, k = 2))
  expect_error(quick(map, a, k = 2), ".region", class = "geoseam_error_input")
})

test_that("border complexity counts 0.4 by default, by count, by length and within groups", {
  nc <- nc_map()
  for (border in c("count", "length")) {
    fit <- quick(nc, c(sids, nonwhite), k = 6, border = border)
    expect_identical(fit$region, quick(nc, c(sids, nonwhite), k = 6, border = border, simplicity = 0.4)$region)
    expect_equal(sum(geoseam:::border_prices(fit$problem)), 40) # all borders are 100 percent of them
    expect_lt(glance(fit)$border_complexity, glance(quick(nc, c(sids, nonwhite), k = 6, border = border, simplicity = 0))$border_complexity)
  }
  nc$half <- seq_len(nrow(nc)) %% 100 < 50
  regions <- function(...) {
    withr::local_seed(1)
    out <- dplyr::mutate(
      dplyr::group_by(nc, half),
      region = geoseam_vec(dplyr::pick(sids, nonwhite), geometry, k = 3, islands = "link", effort = 0.2, ...)
    )
    out$region
  }
  suppressMessages(expect_identical(regions(), regions(simplicity = 0.4)))
})

test_that("a map of one place is one region, and nothing is said about seams", {
  one <- squares(1, 1)
  expect_silent(fit <- geoseam(one, a, k = 1, effort = 0.01, seed = 1))
  expect_equal(as.integer(augment(fit)$.region), 1L)
})

test_that("the number of cores changes nothing but the time", {
  nc <- nc_map()
  one <- quick(nc, c(sids, nonwhite), k = 5, cores = 1)
  for (cores in 2:4) expect_identical(quick(nc, c(sids, nonwhite), k = 5, cores = cores)$region, one$region)
  withr::local_options(geoseam.cores = 3)
  fit <- quick(nc, c(sids, nonwhite), k = 5)
  expect_identical(fit$problem$cores, 3L)
  expect_identical(fit$region, one$region)
  for (bad in list(0, 1.5, NA, "2", 1:2)) expect_error(quick(nc, sids, k = 5, cores = bad), class = "geoseam_error_input")
})

test_that("very small regions are named, unless min_size was given", {
  one_odd <- function(n) { d <- squares(4, n); d$a <- 0; d$a[1] <- 100; d }
  expect_message(fit <- quick(one_odd(5), a, k = 2), "1 of the 2 regions is very small, against an average of 10: 1 \\(1 place\\)", class = "geoseam_message_small")
  expect_identical(as.vector(table(fit$region)), c(1L, 19L))
  expect_message(quick(one_odd(5), a, k = 2), "min_size = 3.*quarter", class = "geoseam_message_small")
  expect_no_message(quick(one_odd(5), a, k = 2, min_size = 0), class = "geoseam_message_small")
  expect_no_message(quick(one_odd(5), a, k = 2, min_size = 3), class = "geoseam_message_small")
  expect_no_message(quick(squares(1, 6), a, k = 3), class = "geoseam_message_small") # the average is 2
  # in the units of weight, where one place can be plenty
  d <- one_odd(5)
  d$people <- c(500, rep(100, 19))
  expect_no_message(quick(d, a, k = 2, weight = people), class = "geoseam_message_small")
  d$people[1] <- 5
  expect_message(quick(d, a, k = 2, weight = people), "average of 952: 1 \\(5 in weight\\)", class = "geoseam_message_small")
  # as a vector too, and once, not again for each option left out
  expect_message(geoseam_vec(d$a, d$geometry, k = 2, effort = 0.1, seed = 1), class = "geoseam_message_small")
  expect_no_message(compare_options(fit), class = "geoseam_message_small")
  # a place cut off by never_cross could not be in a larger region
  d$own <- c("x", rep("y", 19))
  suppressMessages(expect_no_message(quick(d, a, k = 2, seams = seam(own, never_cross = TRUE)), class = "geoseam_message_small"), classes = "geoseam_message_alone")
})

test_that("a search that finds nothing says what to loosen", {
  # one place in the middle and four around it: two regions of two or more are impossible, which only the search can tell
  star <- data.frame(v = 1:5)
  nb <- list(2:5, 1L, 1L, 1L, 1L)
  error <- expect_error(geoseam(star, v, k = 2, nb = nb, min_size = 2, effort = 0.05, seed = 1), class = "geoseam_error_not_found")
  text <- gsub("\\s+", " ", cli::ansi_strip(conditionMessage(error)))
  expect_match(text, "No division into 2 regions was found.", fixed = TRUE)
  expect_match(text, "or loosen `min_size`.", fixed = TRUE)
  expect_no_match(text, "max_size", fixed = TRUE)
})
