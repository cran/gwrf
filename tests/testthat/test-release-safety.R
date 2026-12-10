test_that("independent or capped neighborhoods reject inconsistent location geometry", {
  xy <- cbind(c(0, 100, 2, 2), 0)
  ids <- c("A", "A", "B", "B")
  expect_error(build_neighbors(xy, bandwidth = 2, focal_coords = c(0, 0),
                               neighbor_unit = "location", location_id = ids),
               "one coordinate pair")
  expect_error(build_neighbors(xy, focal_index = 1L, bandwidth = 2,
                               neighbor_unit = "location", location_id = ids,
                               max_distance = 3), "one coordinate pair")
  # Legacy indexed behavior remains unchanged without the new options.
  expect_equal(build_neighbors(xy, focal_index = 1L, bandwidth = 1,
                               neighbor_unit = "location", location_id = ids)$neighbor_index,
               1:2)
  xy[2L, 1L] <- Inf
  expect_error(build_neighbors(xy, focal_index = 1L, bandwidth = 2,
                               max_distance = 3), "finite candidate coordinates")
})

test_that("large adaptive counts are bounded before integer conversion", {
  xy <- cbind(1:5, 0)
  expect_equal(build_neighbors(xy, bandwidth = 3e9,
                               focal_coords = c(0, 0))$neighbor_index, 1:5)
  expect_equal(build_neighbors(xy, bandwidth = 3e9, focal_coords = c(0, 0),
                               neighbor_unit = "location", location_id = 1:5)$neighbor_index,
               1:5)
})

test_that("independent model formulas cannot reuse the response or external columns", {
  dat <- data.frame(y = 1:20, x = 1:20)
  xy <- cbind(1:20, 0)
  target <- data.frame(y = 999, x = 1, z = 2)
  local <- function(f) fit_local_rf(dat, f, xy, bandwidth = 15,
                                     focal_coords = c(0, 0), newdata = target)
  batch <- function(f) fit_gwrf(f, dat, xy, bandwidth = 15,
                                newcoords = cbind(0, 0), newdata = target,
                                verbose = FALSE)
  for (run in list(local, batch)) {
    expect_error(run(y ~ y + x), "response cannot also be a predictor")
    expect_error(run(log(y) ~ x), "single response column by name")
    expect_error(run(y ~ z), "columns of data")
  }
  expect_error(cv_gwrf(y ~ x, dat, xy, rep(1:2, each = 10), bandwidth = 15,
                       location_id = "y"), "response cannot be used as a location_id")
  expect_error(fit_gwrf(y ~ x, dat, xy, bandwidth = 15,
                        neighbor_unit = "location", location_id = "y",
                        newcoords = cbind(0, 0), newdata = target),
               "response cannot be used as a location_id")
})

test_that("prediction extractors reject accidental new-location requests", {
  tab <- data.frame(prediction = c(1, 2))
  fits <- list(structure(list(local_results = tab), class = "gwrf_fit"),
               structure(list(local_results = tab), class = "gwrf_cv"),
               structure(list(location_results = tab), class = "gwrf_cv_repeated"))
  for (fit in fits) {
    expect_equal(predict(fit), c(1, 2))
    expect_error(predict(fit, newdata = data.frame(x = 1)), "only retrieves")
    expect_error(predict(fit, data.frame(x = 1)), "only retrieves")
    expect_error(predict(fit, newcoords = cbind(0, 0)), "only retrieves")
  }
})
