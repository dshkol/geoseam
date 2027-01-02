# Six columns and four rows of unit squares; inner points are at .5. Which pairs a seam marks is known.
map <- function(crs = sf::NA_crs_) squares(4, 6, crs = crs)

marked <- function(data, x, ..., simplicity = 0.4) {
  fit <- quick(data, c(a, b), k = 4, simplicity = simplicity, seams = seam(!!x, ...))
  pairs <- fit$problem$pairs
  list(from = pairs$from, to = pairs$to, on = unname(fit$problem$marks[, 1]))
}
expect_between <- function(got, data, west) { # the pairs on the seam join column `west` to the one east of it
  expect_identical(got$on, data$col[got$from] <= west & data$col[got$to] > west | data$col[got$to] <= west & data$col[got$from] > west)
}

test_that("a line on the borders marks the pairs on either side", {
  expect_between(marked(map(), line(c(3, -1), c(3, 5))), map(), 3)
})

test_that("a line shifted off the borders marks the same pairs", {
  for (shift in c(-0.4, -0.1, 0.1, 0.4)) {
    expect_between(marked(map(), line(c(3 + shift, -1), c(3 + shift, 5))), map(), 3)
  }
})

test_that("a line through the middle of a column separates the inner points on its two sides", {
  expect_between(marked(map(), line(c(3.45, -1), c(3.45, 5))), map(), 3) # just west of the inner points of column 4
  expect_between(marked(map(), line(c(3.55, -1), c(3.55, 5))), map(), 4) # just east of them
})

test_that("a line exactly through the inner points puts them all on one side of it", {
  got <- marked(map(), line(c(3.5, -1), c(3.5, 5)))
  expect_identical(sum(got$on), 4L)
  expect_between(got, map(), 3)
  level <- marked(map(), line(c(-1, 2.5), c(9, 2.5)))
  expect_identical(sum(level$on), 6L)
  expect_identical(level$on, map()$row[level$from] <= 2 & map()$row[level$to] > 2)
})

test_that("a double line counts once, not as crossed and crossed back", {
  road <- c(line(c(2.95, -1), c(2.95, 5)), line(c(3.05, -1), c(3.05, 5)))
  expect_between(marked(map(), road), map(), 3)
  expect_between(marked(map(), sf::st_union(road)), map(), 3)
})

test_that("a dead-end line marks only the pairs it passes between", {
  data <- map()
  got <- marked(data, line(c(3, 0), c(3, 1.9))) # past rows 1 and 2
  low <- data$row[got$from] + data$row[got$to] <= 4
  west <- pmin(data$col[got$from], data$col[got$to]) == 3 & data$col[got$from] != data$col[got$to]
  expect_identical(got$on, west & low)
})

test_that("a layer in another CRS is moved to the data's", {
  data <- map(32617)
  sf::st_geometry(data) <- sf::st_set_crs(sf::st_geometry(data) * 1000 + c(500000, 4e6), 32617)
  road <- sf::st_transform(sf::st_set_crs(line(c(3, -1), c(3, 5)) * 1000 + c(500000, 4e6), 32617), 4326)
  expect_between(marked(data, road), data, 3)
  areas <- sf::st_make_grid(data, n = c(2, 1)) # breaks at column 3
  expect_between(marked(data, sf::st_transform(areas, 4326)), data, 3)
  expect_error(marked(map(), road), "CRS", class = "geoseam_error_seam")
})

test_that("a wide river drawn as a polygon is an area, or a barrier if asked", {
  river <- sf::st_sfc(sf::st_polygon(list(rbind(c(2.7, -1), c(3.3, -1), c(3.3, 5), c(2.7, 5), c(2.7, -1)))))
  expect_between(marked(map(), river, as = "barrier"), map(), 3)
  data <- map()
  suppressMessages(got <- marked(data, river)) # columns 3 and 4 lie in it, the others outside
  wet <- data$col %in% 3:4
  expect_identical(got$on, wet[got$from] != wet[got$to])
  # every place it touches lies mostly outside it, which counties never do
  expect_message(suppressMessages(marked(data, river), class = "geoseam_message_outside"), "8 of the 8 places.*as = \"barrier\"", class = "geoseam_message_barrier")
  expect_no_message(marked(data, river, as = "barrier"), class = "geoseam_message_barrier")
})

test_that("touching a polygon barrier counts", {
  pond <- sf::st_sfc(sf::st_polygon(list(rbind(c(3, 0.5), c(3.2, 1), c(2.8, 1), c(3, 0.5))))) # its tip on the way from column 3 to 4
  data <- map()
  got <- marked(data, pond, as = "barrier")
  expect_true(got$on[got$from == 3 & got$to == 4])
})

test_that("polygons are areas by the largest share, with a word about places astride", {
  areas <- sf::st_sfc(lapply(c(0, 3.2), function(x) sf::st_polygon(list(rbind(c(x, 0), c(x + 3.2, 0), c(x + 3.2, 4), c(x, 4), c(x, 0))))))
  expect_message(got <- marked(map(), areas), class = "geoseam_message_straddle")
  expect_between(got, map(), 3)
  suppressMessages(expect_message(got <- marked(map(), areas[1]), class = "geoseam_message_outside"))
  expect_between(got, map(), 4) # it reaches into column 4, which no other polygon covers
})

test_that("a seam is a column, a vector or something from outside the data", {
  data <- map()
  data$side <- ifelse(data$col > 3, "east", "west")
  expect_between(marked(data, quote(side)), data, 3)
  expect_between(marked(data, quote(col > 3)), data, 3)
  outside <- factor(data$side)
  expect_identical(pairs_marked(quick(data, a, k = 3, simplicity = 0.4, seams = seam(outside))), 4L)
  expect_between(marked(data, quote(.data[["side"]])), data, 3)
  plain <- sf::st_drop_geometry(data)
  fit <- geoseam(plain, a, k = 3, nb = sharing(data), simplicity = 0.4, seams = seam(side), effort = 0.2, seed = 1)
  expect_identical(pairs_marked(fit), 4L)
})

test_that("strength draws borders to the seam, and passes 1", {
  data <- map()
  data$side <- data$col > 3
  along <- function(strength) glance(quick(data, c(a, b), k = 5, simplicity = 0.8, seams = seam(side, strength = strength)))$along_seams
  expect_gte(along(3), along(0))
  hard <- quick(data, c(a, b), k = 4, simplicity = 3, seams = seam(side, strength = 4))
  expect_true(all(tapply(data$side, hard$region, function(v) length(unique(v))) == 1))
})

test_that("what a border on a seam counts is what the documentation says", {
  data <- map()
  data$side <- data$col > 3
  fit <- quick(data, a, k = 3, simplicity = 0.5, seams = list(seam(side, strength = 0.5), seam(row > 2, strength = 3), seam(col > 1, never_cross = TRUE)))
  price <- geoseam:::border_prices(fit$problem)
  marks <- fit$problem$marks
  strength <- pmax(0.5 * marks[, 1], 3 * marks[, 2])
  expect_equal(price, 50 / nrow(marks) * (1 - strength))
  expect_lt(min(price), 0)
  expect_identical(glance(fit)$seam_pairs[[1]]$seam, c("side", "row > 2", "col > 1"))
  expect_identical(pairs_marked(fit), c(4L, 6L, 4L))
})

test_that("seams with simplicity 0 are an error, unless they are never crossed", {
  expect_no_error(quick(map(), a, k = 3, seams = seam(row > 2)))
  expect_error(quick(map(), a, k = 3, simplicity = 0, seams = seam(row > 2)), "simplicity = 0.*default of 0.4", class = "geoseam_error_seam")
  expect_no_error(quick(map(), a, k = 3, simplicity = 0, seams = seam(row > 2, never_cross = TRUE)))
})

test_that("never_cross holds for columns, lines and polygons", {
  data <- map()
  road <- line(c(3.1, -1), c(3.1, 5))
  river <- sf::st_buffer(road, 0.1)
  for (s in list(seam(col > 3, never_cross = TRUE), seam(road, never_cross = TRUE), seam(river, never_cross = TRUE, as = "barrier"))) {
    for (k in list(2, 5, c(1, 6))) {
      fit <- quick(data, c(a, b), k = k, seams = s)
      expect_true(all(tapply(data$col > 3, fit$region, function(v) length(unique(v))) == 1))
      expect_true(connected(fit$region, sharing(data)))
    }
  }
})

test_that("never_cross that leaves more areas than regions says so, and names places cut off", {
  data <- map()
  expect_error(quick(data, a, k = 3, seams = seam(row, never_cross = TRUE)), "4 separate areas.*3 regions", class = "geoseam_error_areas")
  corner <- line(c(1, -1), c(1, 1), c(-1, 1))
  expect_error(quick(data, a, k = 1, seams = seam(corner, never_cross = TRUE)), "row 1 is cut off", class = "geoseam_error_areas")
  expect_message(fit <- quick(data, a, k = 3, seams = seam(corner, never_cross = TRUE)), "row 1 is cut off", class = "geoseam_message_alone")
  expect_identical(sum(fit$region == fit$region[1]), 1L)
  expect_error(quick(data, a, k = 3, min_size = 2, seams = seam(corner, never_cross = TRUE)), class = "geoseam_error_impossible") |> suppressMessages()
})

test_that("linking islands does not lead across a seam that is never crossed", {
  data <- map()
  data <- data[data$col != 3, ]
  road <- line(c(2.5, -1), c(2.5, 5))
  suppressMessages({
    expect_error(quick(data, a, k = 1, islands = "link", seams = seam(road, never_cross = TRUE)), class = "geoseam_error_areas")
    expect_message(quick(data, a, k = 4, islands = "link", seams = seam(road, never_cross = TRUE)), "Not joined")
    fit <- quick(data, c(a, b), k = 4, islands = "link", seams = seam(road, never_cross = TRUE))
  })
  expect_true(all(tapply(data$col > 3, fit$region, function(v) length(unique(v))) == 1))
})

test_that("a piece cut off inside its own area is linked within it", {
  data <- squares(6, 6)
  data$county <- ifelse(data$col <= 3, "west", "east")
  data$a[data$row == 3 & data$col <= 3] <- NA # rows 13 to 15: the west falls into two pieces
  county <- seam(county, never_cross = TRUE)
  told <- testthat::capture_messages(fit <- quick(data, a, k = 2, min_size = 9, na = "omit", islands = "link", seams = county))
  expect_match(told, "same side.*by row: 7 to 19|same side.*by row: [789] to (19|20|21)", all = FALSE)
  expect_identical(as.vector(table(fit$region)), c(15L, 18L))
  expect_true(all(tapply(data$county, fit$region, function(v) length(unique(v))) == 1))
  expect_error(
    quick(data, a, k = 4, min_size = 9, na = "omit", seams = county),
    "min_size.*rows 1, 2, 3, 4, 5, 6.*7, 8, 9|rows 1, 2, 3, 7, 8, 9 \\(6 places\\).*min_size.* to 6.*link.*3 places with missing",
    class = "geoseam_error_impossible"
  )
  # nothing else on its side: it stays apart, and the message says what to do
  data$county[c(1, 2)] <- "corner"
  expect_error(
    quick(data, a, k = 4, weight = row * 1000, min_size = 9000, na = "omit", islands = "link", seams = county),
    "rows 1, 2 \\(2,000 in weight\\)", class = "geoseam_error_impossible"
  ) |> suppressMessages()
})

test_that("a piece is linked past the end of a barrier, not across it", {
  data <- squares(5, 5)
  data <- data[!(data$row == 2 | (data$row == 1 & data$col == 5)), ] # row 1, columns 1 to 4, is apart
  wall <- line(c(-1, 1.5), c(3.2, 1.5)) # over columns 1 to 3
  expect_message(fit <- quick(data, a, k = 1, islands = "link", seams = seam(wall, never_cross = TRUE)), "by row: 4 to 8")
  expect_identical(glance(fit)$k, 1L)
  wall <- line(c(-1, 1.5), c(9, 1.5))
  expect_message(
    fit <- quick(data, a, k = 2, islands = "link", seams = seam(wall, never_cross = TRUE)),
    "Not joined.*rows 1, 2, 3, 4", class = "geoseam_message_islands"
  )
  expect_identical(as.vector(table(fit$region)), c(4L, 15L))
  # two sides of a map are not joined round the outside, however short the wall falls at the edge
  bay <- squares(4, 5)
  bay <- bay[bay$col < 3 | bay$row != 2, ] # columns 3 to 5 of row 2 are water
  bay$a[3] <- NA # row 1, column 3; columns 4 and 5 are cut off from their side
  shore <- line(c(-1, 1), c(2, 1))
  expect_message(fit <- quick(bay, a, k = 2, na = "omit", islands = "link", seams = seam(shore, never_cross = TRUE)), "by row: 2 to 4\\.")
  expect_identical(which(fit$region == fit$region[1]), c(1L, 2L, 4L, 5L))
  # both at once: the nearest place in the area is behind the wall
  data$half <- data$col <= 3
  both <- list(seam(half, never_cross = TRUE), seam(line(c(-1, 1.5), c(2.2, 1.5)), never_cross = TRUE))
  expect_message(fit <- quick(data, a, k = 2, islands = "link", seams = both), "by row: 3 to 7 and 4 to 8|by row: 4 to 8 and 3 to 7")
  expect_true(all(tapply(data$half, fit$region, function(v) length(unique(v))) == 1))
})

test_that("a layer that marks nothing, or most pairs, gives a warning", {
  expect_warning(quick(map(), a, k = 3, simplicity = 0.3, seams = seam(line(c(50, 0), c(50, 9)))), "no neighbouring", class = "geoseam_warning_seam")
  streets <- do.call(c, c(lapply(1:5, function(x) line(c(x, 0), c(x, 4))), lapply(1:3, function(y) line(c(0, y), c(6, y)))))
  expect_warning(quick(map(), a, k = 3, simplicity = 0.3, seams = seam(streets)), "nearly everywhere", class = "geoseam_warning_seam")
})

test_that("layers that make no sense are refused", {
  bad <- function(x, ...) expect_error(quick(map(), a, k = 3, simplicity = 0.3, seams = seam(!!x, ...)), class = "geoseam_error_seam")
  road <- line(c(3, 0), c(3, 4))
  lake <- sf::st_buffer(road, 0.1)
  bad(sf::st_sfc(sf::st_point(c(1, 1))))
  bad(sf::st_sfc(sf::st_point(c(1, 1))), as = "barrier")
  bad(c(road, lake))
  bad(road, as = "areas")
  bad(road[0])
  bad(quote(col), as = "barrier")
  bad(1:3)
  bad(quote(list(1)))
  expect_between(marked(map(), c(road, lake), as = "barrier"), map(), 3)
  expect_error(quick(map(), a, k = 3, simplicity = 0.3, seams = "col"), class = "geoseam_error_seam")
  expect_error(seam(col, strength = -1), class = "geoseam_error_input")
  expect_error(seam(), class = "geoseam_error_seam")
  expect_error(quick(sf::st_drop_geometry(map()), a, k = 3, simplicity = 0.3, seams = seam(road), nb = as.list(c(2:24, 1))), "no geometry", class = "geoseam_error_seam")
})

test_that("missing values in a seam column are treated as in any other column", {
  data <- map()
  data$side <- ifelse(data$col > 3, "east", NA)
  expect_error(quick(data, a, k = 3, simplicity = 0.3, seams = seam(side)), "side", class = "geoseam_error_missing")
  data$side <- replace(as.character(data$col > 3), 2, NA)
  expect_identical(which(is.na(quick(data, a, k = 3, simplicity = 0.3, seams = seam(side), na = "omit")$region)), 2L)
})

test_that("seam() prints what it holds", {
  expect_snapshot(seam(county, strength = 2))
  expect_snapshot(seam(rivers, never_cross = TRUE))
})

test_that("the message for a seam in the wrong form says how to put it right", {
  data <- map(32617)
  refused <- function(x, match) expect_error(quick(data, a, k = 3, seams = seam(!!x)), match, class = "geoseam_error_seam")
  road <- line(c(3, 0), c(3, 4))
  refused("roads.gpkg", "st_read")
  refused(road[[1]], "st_sfc")
  refused(data.frame(a = 1), "st_as_sf")
  refused(road, "The seam has none.*st_set_crs")
  expect_error(quick(map(), a, k = 3, seams = seam(!!sf::st_set_crs(road, 32617))), "The data has none", class = "geoseam_error_seam")
  expect_no_match(conditionMessage(tryCatch(quick(data, a, k = 3, seams = seam("river")), error = identity)), "st_read")
})

test_that("a column with a value of its own for each place gives a warning", {
  data <- map()
  data$id <- paste0("place ", seq_len(nrow(data)))
  expect_warning(quick(data, a, k = 3, seams = seam(id)), "different value for every place", class = "geoseam_warning_seam")
  expect_no_warning(quick(data, a, k = 3, seams = seam(col)))
})
