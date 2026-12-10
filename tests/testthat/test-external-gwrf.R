test_that("independent GWRF predicts target rows in order", {
  coords <- cbind(1:30, 0)
  dat <- data.frame(y = sin(1:30) + 1:30, x = 1:30)
  targets <- data.frame(x = c(20.5, 5.5, 15.5))
  target_coords <- cbind(c(20.5, 5.5, 15.5), 0)
  args <- list(formula = y ~ x, data = dat, coords = coords,
               bandwidth = 16, kernel = "gaussian", num.trees = 20,
               seed = 42, verbose = FALSE, num.threads = 1L,
               newdata = targets, newcoords = target_coords,
               keep_local_models = TRUE)
  fit <- do.call(fit_gwrf, args)
  expect_s3_class(fit, "gwrf_fit")
  expect_identical(fit$prediction_mode, "independent")
  expect_equal(fit$local_results$focal_index, 1:3)
  expect_equal(fit$local_results$x, target_coords[, 1])
  expect_equal(fit$local_results$y, target_coords[, 2])
  expect_equal(fit$newcoords, target_coords)
  expect_equal(fit$data, dat)
  expect_equal(fit$coords, coords)
  expect_true(all(is.finite(predict(fit))))
  expect_true(all(is.na(fit$local_results$observed)))
  expect_true(all(is.na(fit$local_results$residual)))
  expect_equal(fit$diagnostics, list(rmse = NA_real_, mae = NA_real_,
                                     r2 = NA_real_, n_focal = 3L))
  expect_equal(vapply(fit$local_models, `[[`, integer(1), "focal_index"), 1:3)
  expect_true(all(vapply(fit$local_models, function(m) {
    inherits(m$ranger_model, "ranger")
  }, logical(1))))

  direct <- lapply(1:3, function(i) {
    fit_local_rf(dat, y ~ x, coords, bandwidth = 16, kernel = "gaussian",
                 num.trees = 20, seed = 42, num.threads = 1L,
                 focal_coords = target_coords[i, ],
                 newdata = targets[i, , drop = FALSE])
  })
  expect_equal(predict(fit), vapply(direct, `[[`, numeric(1), "prediction"),
               tolerance = 1e-12)
  expect_equal(fit$local_results$local_bandwidth,
               vapply(direct, `[[`, numeric(1), "local_bandwidth"))
  expect_equal(fit$local_results$vi_x,
               vapply(direct, function(m) unname(m$variable_importance["x"]),
                      numeric(1)), tolerance = 1e-12)

  # Even if target responses are supplied, they must never affect local fits.
  args$newdata$y <- c(1e9, NA_real_, -1e9)
  expect_equal(do.call(fit_gwrf, args)$local_results, fit$local_results)
})

test_that("independent fitting supports repeated training locations", {
  dat <- data.frame(y = 1:24 + sin(1:24), x = 1:24,
                    site = rep(LETTERS[1:6], each = 4))
  coords <- cbind(rep(1:6, each = 4), 0)
  fit <- fit_gwrf(y ~ x, dat, coords, bandwidth = 3,
                  neighbor_unit = "location", location_id = "site",
                  newdata = data.frame(x = c(8, 15)),
                  newcoords = cbind(c(2.5, 4.5), 0), kernel = "gaussian",
                  importance = "none", num.trees = 20, seed = 2,
                  verbose = FALSE, num.threads = 1L)
  expect_equal(fit$local_results$n_local, c(12, 12))
  expect_equal(fit$local_results$local_bandwidth, c(1.5, 1.5))
  expect_true(all(is.finite(predict(fit))))
  expect_null(fit$local_models)
})

test_that("independent fitting retains unsupported targets", {
  coords <- cbind(1:30, 0)
  dat <- data.frame(y = 1:30 + sin(1:30), x = 1:30)
  fit <- fit_gwrf(y ~ x, dat, coords, bandwidth = 7, adaptive = FALSE,
                  newdata = data.frame(x = c(15, 100)),
                  newcoords = cbind(c(15, 100), 0),
                  num.trees = 20, seed = 42, importance = "none",
                  verbose = FALSE, num.threads = 1L)
  expect_equal(fit$local_results$focal_index, 1:2)
  expect_true(is.finite(predict(fit)[1]))
  expect_identical(predict(fit)[2], NA_real_)
  expect_equal(fit$local_results$n_local, c(15, 0))
  expect_equal(fit$diagnostics$n_focal, 2L)
  expect_identical(fit$diagnostics$r2, NA_real_)
})

test_that("independent GWRF validates paired target inputs", {
  coords <- cbind(1:20, 0)
  dat <- data.frame(y = 1:20, x = 1:20)
  args <- list(formula = y ~ x, data = dat, coords = coords,
               bandwidth = 15, verbose = FALSE,
               newdata = data.frame(x = c(3, 7)),
               newcoords = cbind(c(3.5, 7.5), 0))
  check <- function(...) {
    overrides <- list(...)
    call_args <- args
    call_args[names(overrides)] <- overrides
    do.call(fit_gwrf, call_args)
  }
  expect_error(check(newcoords = NULL), "supplied together")
  expect_error(check(newdata = NULL), "supplied together")
  expect_error(check(focal_indices = 1L), "not both")
  expect_error(check(newdata = data.frame(x = numeric())), "nonempty")
  expect_error(check(newcoords = cbind(3.5, 0)), "per row")
  expect_error(check(newcoords = cbind(c(3.5, NA_real_), 0)), "finite")
  expect_error(check(newdata = data.frame(z = c(3, 7))), "missing predictors")
})

test_that("parallel independent focal fitting matches serial fitting", {
  skip_on_os("windows")
  coords <- cbind(1:30, 0)
  dat <- data.frame(y = 1:30 + sin(1:30), x = 1:30)
  args <- list(formula = y ~ x, data = dat, coords = coords,
               bandwidth = 16, num.trees = 20, seed = 42, verbose = FALSE,
               num.threads = 1L, newdata = data.frame(x = c(4, 10, 20)),
               newcoords = cbind(c(4.5, 10.5, 20.5), 0))
  serial <- do.call(fit_gwrf, c(args, list(n_workers = 1L)))
  parallel <- do.call(fit_gwrf, c(args, list(n_workers = 2L)))
  expect_equal(parallel$local_results, serial$local_results, tolerance = 1e-12)
  expect_equal(parallel$diagnostics, serial$diagnostics)
})
