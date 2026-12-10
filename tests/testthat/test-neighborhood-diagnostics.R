test_that("adaptive CV reports interpretable support disruption", {
  xy <- cbind(1:24, 0)
  dat <- data.frame(y = sin(1:24), x = cos(1:24))
  args <- list(formula = y ~ x, data = dat, coords = xy,
               folds = rep(1:2, each = 12), bandwidth = 12,
               kernel = "gaussian", num.trees = 10, importance = "none",
               seed = 42, verbose = FALSE, num.threads = 1L)
  a <- do.call(cv_gwrf, args)
  b <- do.call(cv_gwrf, c(args, list(neighborhood_diagnostics = TRUE)))
  r <- b$local_results
  expect_equal(r[, names(a$local_results)], a$local_results)
  expect_equal(b$diagnostics, a$diagnostics)
  expect_false("reference_bandwidth" %in% names(a$local_results))
  expect_equal(r$reference_bandwidth[1], 11)
  expect_equal(r$local_bandwidth[1], 23)
  expect_equal(r$bandwidth_inflation[1], 23 / 11)
  expect_equal(r$neighbor_retention[1], 0)
  expect_equal(r$reference_n_units[1], 12)
  expect_equal(r$n_neighbor_units[1], 12)
  expect_equal(r$n_neighbor_rows[1], 12)
  expect_equal(r$n_positive_weight[1], 12)
  expect_equal(r$nearest_train_distance[1], 12)
  w <- kernel_weights(12:23, 23, "gaussian")
  expect_equal(r$effective_sample_size[1], sum(w)^2 / sum(w^2))
  expect_equal(r$directional_imbalance[1], 1)
  expect_true(all(r$neighbor_retention >= 0 & r$neighbor_retention <= 1))
  expect_equal(r$focal_index, seq_len(24))
  changed <- args
  changed$data$y[1:12] <- changed$data$y[1:12] + 1e6
  c <- do.call(cv_gwrf, c(changed, list(neighborhood_diagnostics = TRUE)))
  expect_equal(predict(b)[1:12], predict(c)[1:12])
  added <- setdiff(names(r), names(a$local_results))
  expect_equal(r[, added], c$local_results[, added])
})

test_that("empty fixed neighborhoods retain diagnostic rows and report zero weights", {
  xy <- cbind(1:24, 0)
  dat <- data.frame(y = 1:24, x = 1:24)
  cv <- cv_gwrf(y ~ x, dat, xy, rep(1:2, each = 12), bandwidth = 0.1,
                adaptive = FALSE, neighborhood_diagnostics = TRUE,
                num.trees = 5, verbose = FALSE, importance = "none",
                num.threads = 1L)
  r <- cv$local_results
  expect_true(all(is.na(r$prediction)))
  expect_true(all(r$effective_sample_size == 0))
  expect_true(all(r$n_positive_weight == 0))
  expect_true(all(r$n_neighbor_rows == 0))
  expect_true(all(r$bandwidth_inflation == 1))
  expect_true(all(r$neighbor_retention == 0))
  expect_true(all(is.na(r$directional_imbalance)))
  expect_equal(r$nearest_train_distance, c(12:1, 1:12))
})

test_that("local weight diagnostics use complete rows and actual case weights", {
  xy <- cbind(1:15, 0)
  dat <- data.frame(y = sin(1:15), x = cos(1:15))
  dat$y[2] <- NA_real_
  args <- list(data = dat, formula = y ~ x, coords = xy,
               focal_coords = c(0, 0), newdata = data.frame(x = 0.5),
               bandwidth = 15, num.trees = 10, importance = "none",
               seed = 2, num.threads = 1L, neighborhood_diagnostics = TRUE)
  a <- do.call(fit_local_rf, args)
  d <- a$neighborhood_diagnostics
  expect_equal(a$n_local, 14)
  expect_equal(d$n_neighbor_rows, 15)
  expect_equal(d$n_positive_weight, 13)
  w <- kernel_weights((1:15)[-2], 15)
  expect_equal(d$effective_sample_size, sum(w)^2 / sum(w^2))
  b <- do.call(fit_local_rf, c(args, list(use_case_weights = FALSE)))
  expect_equal(b$neighborhood_diagnostics$n_positive_weight, 14)
  expect_equal(b$neighborhood_diagnostics$effective_sample_size, 14)
  expect_equal(d$directional_imbalance, 1)
  # The compact kernel gives every observation zero weight here.
  args$coords <- cbind(rep(1, 15), 0)
  bad <- do.call(fit_local_rf, args)
  expect_true(is.na(bad$prediction))
  expect_equal(bad$neighborhood_diagnostics$effective_sample_size, 0)
})

test_that("location diagnostics count units and rows separately", {
  loc <- rep(1:12, each = 3)
  xy <- cbind(loc, 0)
  dat <- data.frame(y = sin(1:36), x = cos(1:36), site = letters[loc])
  cv <- cv_gwrf(y ~ x, dat, xy, rep(1:3, each = 12), bandwidth = 5,
                neighbor_unit = "location", location_id = "site",
                kernel = "gaussian", num.trees = 5, importance = "none",
                seed = 1, verbose = FALSE, num.threads = 1L,
                neighborhood_diagnostics = TRUE)
  r <- cv$local_results
  expect_equal(r$reference_n_units, rep(5, 36))
  expect_equal(r$n_neighbor_units, rep(5, 36))
  expect_equal(r$n_neighbor_rows, rep(15, 36))
  expect_equal(r$neighbor_retention[1:3], rep(1 / 5, 3))
  expect_equal(r$bandwidth_inflation[1:3], rep(8 / 4, 3))
  expect_equal(r$nearest_train_distance[1:3], rep(4, 3))
})

test_that("balanced and coincident neighborhoods have well-defined direction diagnostics", {
  xy <- cbind(c(-1, 1, 0), 0)
  nb <- build_neighbors(xy, focal_coords = c(0, 0), bandwidth = 2,
                        adaptive = FALSE)
  d <- gwrf_local_support(nb, xy, NULL, c(0, 0), NULL,
                          rep(TRUE, 3), rep(1, 3), TRUE)
  expect_equal(d$directional_imbalance, 0)
  expect_equal(d$effective_sample_size, 3)
  xy <- cbind(rep(0, 4), 0)
  nb <- build_neighbors(xy, focal_coords = c(0, 0), bandwidth = 2)
  d <- gwrf_local_support(nb, xy, NULL, c(0, 0), NULL,
                          rep(TRUE, 2), rep(1, 2), TRUE)
  expect_true(is.na(d$directional_imbalance))
  ref <- gwrf_cv_reference(xy, 1, c("a", "a", "b", "b"), 2, TRUE,
                           "row", NULL, 0)
  expect_true(is.na(ref$bandwidth_inflation))
})

test_that("optional diagnostics agree between serial and parallel fitting", {
  skip_on_os("windows")
  xy <- cbind(1:24, 0)
  dat <- data.frame(y = sin(1:24), x = cos(1:24))
  args <- list(formula = y ~ x, data = dat, coords = xy,
               folds = rep(1:2, each = 12), bandwidth = 12,
               kernel = "gaussian", num.trees = 5, seed = 2,
               importance = "none", verbose = FALSE, num.threads = 1L,
               neighborhood_diagnostics = TRUE)
  a <- do.call(cv_gwrf, c(args, list(n_workers = 1L)))
  b <- do.call(cv_gwrf, c(args, list(n_workers = 2L)))
  expect_equal(a$local_results, b$local_results, tolerance = 1e-12)
  expect_error(do.call(cv_gwrf, within(args, neighborhood_diagnostics <- NA)),
               "neighborhood_diagnostics must be TRUE or FALSE")
})
