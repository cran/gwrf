test_that("adaptive cap limits both selected rows and the kernel radius", {
  xy <- cbind(1:20, 0)
  a <- build_neighbors(xy, focal_coords = c(0, 0), bandwidth = 15)
  b <- build_neighbors(xy, focal_coords = c(0, 0), bandwidth = 15,
                       max_distance = 8.5)
  expect_equal(a$local_bandwidth, 15)
  expect_equal(b$neighbor_index, 1:8)
  expect_equal(b$distances, as.numeric(1:8))
  expect_equal(b$local_bandwidth, 8.5)
  expect_equal(b$unconstrained_bandwidth, 15)
  expect_true(b$bandwidth_capped)
  c <- build_neighbors(xy, focal_coords = c(0, 0), bandwidth = 15,
                       max_distance = 0.5)
  expect_length(c$neighbor_index, 0)
  expect_length(c$distances, 0)
  expect_equal(c$local_bandwidth, 0.5)
  d <- build_neighbors(xy, focal_coords = c(0, 0), bandwidth = 15,
                       max_distance = 20)
  expect_equal(d[names(a)], a)
  expect_false(d$bandwidth_capped)
  e <- build_neighbors(xy, focal_index = 1, bandwidth = 15,
                       max_distance = 2)
  expect_equal(e$neighbor_index, 1:3)
  expect_equal(e$local_bandwidth, 2)
})

test_that("location-based caps retain all rows from eligible locations", {
  ids <- rep(letters[1:6], each = 3)
  xy <- cbind(rep(1:6, each = 3), 0)
  a <- build_neighbors(xy, focal_coords = c(0, 0), bandwidth = 5,
                       neighbor_unit = "location", location_id = ids,
                       max_distance = 3.5)
  expect_equal(a$neighbor_location_id, letters[1:3])
  expect_equal(a$neighbor_index, 1:9)
  expect_equal(a$distances, rep(as.numeric(1:3), each = 3))
  expect_equal(a$local_bandwidth, 3.5)
  expect_equal(a$unconstrained_bandwidth, 5)
  b <- build_neighbors(xy, focal_coords = c(0, 0), bandwidth = 5,
                       neighbor_unit = "location", location_id = ids,
                       max_distance = 0.5)
  expect_length(b$neighbor_index, 0)
  expect_length(b$neighbor_location_id, 0)
  expect_equal(b$local_bandwidth, 0.5)
})

test_that("minimum usable neighbors reflects missing rows and compact kernels", {
  xy <- cbind(1:20, 0)
  dat <- data.frame(y = sin(1:20), x = cos(1:20))
  dat$y[2] <- NA_real_
  args <- list(data = dat, formula = y ~ x, coords = xy,
               focal_coords = c(0, 0), newdata = data.frame(x = 0.5),
               bandwidth = 20, num.trees = 10, importance = "none",
               seed = 2, num.threads = 1L, max_distance = 15)
  a <- do.call(fit_local_rf, c(args, list(min_neighbors = 14)))
  expect_equal(a$n_local, 14)
  expect_equal(a$constraint_diagnostics$n_usable_neighbors, 13)
  expect_equal(a$constraint_diagnostics$fit_status, "insufficient_usable_neighbors")
  expect_true(is.na(a$prediction))
  b <- do.call(fit_local_rf, c(args, list(min_neighbors = 13)))
  expect_true(is.finite(b$prediction))
  expect_equal(b$constraint_diagnostics$fit_status, "ok")
  c <- do.call(fit_local_rf, c(args, list(min_neighbors = 14, use_case_weights = FALSE)))
  expect_true(is.finite(c$prediction))
  expect_equal(c$constraint_diagnostics$n_usable_neighbors, 14)
  args$max_distance <- 0.5
  d <- do.call(fit_local_rf, args)
  expect_true(is.na(d$prediction))
  expect_equal(d$n_local, 0)
  expect_equal(d$constraint_diagnostics$fit_status, "insufficient_complete_rows")
  args$coords <- cbind(rep(1, 20), 0)
  args$max_distance <- 1
  e <- do.call(fit_local_rf, args)
  expect_true(is.na(e$prediction))
  expect_equal(e$constraint_diagnostics$fit_status, "no_positive_weights")
})

test_that("minimum usable locations is not a minimum repeated row count", {
  ids <- rep(letters[1:5], each = 5)
  xy <- cbind(rep(1:5, each = 5), 0)
  dat <- data.frame(y = sin(1:25), x = cos(1:25))
  dat$y[ids == "b"] <- NA_real_
  a <- fit_local_rf(dat, y ~ x, xy, bandwidth = 5,
                    focal_coords = c(0, 0), newdata = data.frame(x = 0),
                    neighbor_unit = "location", location_id = ids,
                    max_distance = 4, min_neighbors = 3,
                    num.trees = 5, importance = "none", num.threads = 1L)
  expect_equal(a$n_local, 15)
  expect_equal(a$constraint_diagnostics$n_usable_neighbors, 2)
  expect_equal(a$constraint_diagnostics$fit_status, "insufficient_usable_neighbors")
  expect_true(is.na(a$prediction))
})

test_that("CV propagates constraints and reports coverage instead of dropping rows", {
  xy <- cbind(1:40, 0)
  dat <- data.frame(y = sin(1:40), x = cos(1:40))
  args <- list(formula = y ~ x, data = dat, coords = xy,
               folds = rep(1:2, each = 20), bandwidth = 15,
               kernel = "gaussian", num.trees = 5, importance = "none",
               seed = 42, verbose = FALSE, num.threads = 1L)
  a <- do.call(cv_gwrf, args)
  b <- do.call(cv_gwrf, c(args, list(max_distance = 12, min_neighbors = 10,
                                     neighborhood_diagnostics = TRUE)))
  r <- b$local_results
  expect_equal(a$diagnostics$coverage, 1)
  expect_true(b$diagnostics$coverage > 0 && b$diagnostics$coverage < 1)
  expect_equal(r$focal_index, seq_len(40))
  expect_true(all(r$local_bandwidth <= 12))
  expect_true(all(r$bandwidth_capped))
  expect_equal(r$unconstrained_bandwidth[1], 34)
  expect_equal(r$reference_bandwidth[1], 12)
  expect_equal(r$bandwidth_inflation[1], 1)
  expect_equal(r$fit_status[1], "insufficient_complete_rows")
  expect_equal(r$fit_status[20], "ok")
  expect_equal(b$diagnostics$coverage, mean(is.finite(r$prediction)))
  expect_equal(is.finite(r$prediction), r$fit_status == "ok")
  expect_equal(b$constraints, list(max_distance = 12, min_neighbors = 10))
  c <- do.call(cv_gwrf, c(args, list(max_distance = 12, min_neighbors = 10)))
  expect_equal(c$local_results, r[, names(c$local_results)])
  d <- do.call(cv_gwrf, c(args, list(max_distance = NULL, min_neighbors = NULL)))
  expect_equal(d$local_results, a$local_results)
  expect_equal(d$diagnostics, a$diagnostics)
})

test_that("constraint validation is explicit", {
  xy <- cbind(1:20, 0)
  expect_error(build_neighbors(xy, 1, 5, max_distance = Inf), "positive finite")
  expect_error(build_neighbors(xy, 1, 5, adaptive = FALSE, max_distance = 2),
               "requires adaptive")
  dat <- data.frame(y = 1:20, x = 1:20)
  expect_error(fit_gwrf(y ~ x, dat, xy, 5, min_neighbors = 1.5), "positive integer")
  expect_error(cv_gwrf(y ~ x, dat, xy, rep(1:2, each = 10), 5, min_neighbors = 6),
               "cannot exceed")
})
