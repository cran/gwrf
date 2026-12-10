# Tests use small, single-threaded forests for reproducibility and speed.
test_that("independent prediction uses eligible training rows only", {
  coords <- cbind(1:30, 0)
  dat <- data.frame(y = sin(1:30) + 1:30, x = 1:30)
  target <- data.frame(x = 10.5)
  args <- list(data = dat, formula = y ~ x, coords = coords,
               bandwidth = 16, focal_coords = c(10.5, 0),
               newdata = target, kernel = "gaussian", num.trees = 30,
               importance = "none", seed = 123, num.threads = 1L)
  out <- do.call(fit_local_rf, args)
  expect_true(is.finite(out$prediction))
  expect_identical(out$focal_index, NA_integer_)
  expect_identical(out$observed, NA_real_)
  expect_identical(out$residual, NA_real_)
  expect_equal(out$n_local, 16)
  expect_equal(out$local_bandwidth, 7.5)

  # Supplying or changing a withheld response must not change the fit or prediction.
  args$newdata$y <- 1e9
  expect_equal(do.call(fit_local_rf, args), out)
  args$newdata$y <- NA_real_
  expect_equal(do.call(fit_local_rf, args), out)

  # Independent direct fit on the known 16 nearest training rows.
  idx <- order(abs(coords[, 1] - 10.5))[1:16]
  w <- exp(-0.5 * (abs(coords[idx, 1] - 10.5) / 7.5)^2)
  set.seed(123)
  manual <- ranger::ranger(y ~ x, data = dat[idx, , drop = FALSE],
                          num.trees = 30, mtry = 1, min.node.size = 5,
                          importance = "none", write.forest = TRUE,
                          keep.inbag = FALSE, respect.unordered.factors = "order",
                          case.weights = w, num.threads = 1L)
  expected <- stats::predict(manual, data = target, num.threads = 1L)$predictions
  expect_equal(out$prediction, as.numeric(expected), tolerance = 1e-12)
})

test_that("indexed and independent predictions agree at the same coordinate", {
  coords <- cbind(1:30, 0)
  dat <- data.frame(y = sin(1:30) + 1:30, x = 1:30)
  indexed <- fit_local_rf(dat, y ~ x, coords, focal_index = 12L,
                          bandwidth = 18, num.trees = 30,
                          importance = "none", seed = 42, num.threads = 1L)
  external <- fit_local_rf(dat, y ~ x, coords, bandwidth = 18,
                           focal_coords = coords[12, ],
                           newdata = dat[12, "x", drop = FALSE],
                           num.trees = 30, importance = "none",
                           seed = 42, num.threads = 1L)
  expect_true(is.finite(external$prediction))
  expect_equal(external$prediction, indexed$prediction, tolerance = 1e-12)
  expect_equal(external$n_local, indexed$n_local)
  expect_equal(external$local_bandwidth, indexed$local_bandwidth)
  expect_equal(indexed$observed, dat$y[12])
})

test_that("independent prediction supports repeated observations at locations", {
  ids <- rep(LETTERS[1:5], each = 4)
  coords <- cbind(rep(1:5, each = 4), 0)
  dat <- data.frame(y = sin(1:20) + 1:20, x = 1:20)
  out <- fit_local_rf(dat, y ~ x, coords, bandwidth = 3,
                      neighbor_unit = "location", location_id = ids,
                      focal_coords = c(2.5, 0), newdata = data.frame(x = 10),
                      kernel = "gaussian", num.trees = 20,
                      importance = "none", seed = 1, num.threads = 1L,
                      keep_model = TRUE)
  expect_equal(out$n_local, 12)
  expect_equal(out$local_bandwidth, 1.5)
  expect_true(is.finite(out$prediction))
  expect_s3_class(out$ranger_model, "ranger")
})

test_that("unsupported independent neighborhoods return missing predictions", {
  dat <- data.frame(y = 1:12, x = 1:12)
  coords <- cbind(rep(c(-1, 1), each = 6), 0)
  target <- data.frame(x = 5)
  empty <- fit_local_rf(dat, y ~ x, coords, bandwidth = 0.5,
                        adaptive = FALSE, focal_coords = c(0, 0),
                        newdata = target)
  expect_equal(empty$n_local, 0)
  expect_identical(empty$prediction, NA_real_)
  expect_null(empty$ranger_model)
  boundary <- fit_local_rf(dat, y ~ x, coords, bandwidth = 1,
                           adaptive = FALSE, focal_coords = c(0, 0),
                           newdata = target)
  expect_equal(boundary$n_local, 12)
  expect_identical(boundary$prediction, NA_real_)
  expect_null(boundary$ranger_model)
  unweighted <- fit_local_rf(dat, y ~ x, coords, bandwidth = 1,
                             adaptive = FALSE, focal_coords = c(0, 0),
                             newdata = target, use_case_weights = FALSE,
                             num.trees = 20, importance = "none", seed = 1,
                             num.threads = 1L)
  expect_true(is.finite(unweighted$prediction))
})

test_that("independent prediction arguments are validated", {
  dat <- data.frame(y = 1:12, x = 1:12)
  coords <- cbind(1:12, 0)
  expect_error(fit_local_rf(dat, y ~ x, coords, bandwidth = 12,
                            focal_coords = c(0, 0)), "supplied together")
  expect_error(fit_local_rf(dat, y ~ x, coords, bandwidth = 12,
                            newdata = data.frame(x = 1)), "supplied together")
  expect_error(fit_local_rf(dat, y ~ x, coords, 1L, 12,
                            focal_coords = c(0, 0), newdata = data.frame(x = 1)),
               "not both")
  expect_error(fit_local_rf(dat, y ~ x, coords, bandwidth = 12,
                            focal_coords = c(0, 0), newdata = data.frame(x = 1:2)),
               "one-row")
  expect_error(fit_local_rf(dat, y ~ x, coords, bandwidth = 12,
                            focal_coords = c(0, 0), newdata = data.frame(z = 1)),
               "missing predictors")
})

test_that("independent prediction expands dot formulas from training columns", {
  coords <- cbind(1:30, 0)
  dat <- data.frame(y = sin(1:30) + 1:30, x = 1:30,
                    z = cos(1:30))
  out <- fit_local_rf(dat, y ~ ., coords, bandwidth = 20,
                      focal_coords = c(10.5, 0), newdata = data.frame(x = 11, z = 0),
                      num.trees = 20, importance = "none", seed = 1,
                      num.threads = 1L)
  expect_true(is.finite(out$prediction))
  expect_error(fit_local_rf(dat, y ~ ., coords, bandwidth = 20,
                            focal_coords = c(10.5, 0), newdata = data.frame(x = 11)),
               "missing predictors")
})
