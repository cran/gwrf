test_that("cross-validation matches independent training-only fits in row order", {
  set.seed(12)
  xy <- as.matrix(expand.grid(x = 1:6, y = 1:6))
  dat <- data.frame(x1 = rnorm(36), x2 = runif(36))
  dat$y <- (1 + xy[, 2] / 6) * dat$x1 + dat$x2
  folds <- rep(c("middle", "north", "south"), each = 12L)
  # Mix row order so grouping by fold does not preserve target order by chance.
  ord <- c(seq(1, 36, by = 2), seq(2, 36, by = 2))
  dat <- dat[ord, , drop = FALSE]
  xy <- xy[ord, , drop = FALSE]
  folds <- folds[ord]
  args <- list(bandwidth = 15, kernel = "gaussian", num.trees = 15,
               seed = 123, verbose = FALSE, num.threads = 1L,
               importance = "none")
  fit <- do.call(cv_gwrf, c(list(formula = y ~ x1 + x2, data = dat,
                                  coords = xy, folds = folds,
                                  keep_local_models = TRUE), args))
  expect_s3_class(fit, "gwrf_cv")
  expect_identical(fit$local_results$focal_index, seq_len(nrow(dat)))
  expect_identical(fit$local_results$fold, folds)
  expect_equal(fit$local_results$observed, dat$y)
  expect_equal(fit$local_results$x, unname(xy[, 1]))
  expect_equal(fit$local_results$y, unname(xy[, 2]))
  expect_equal(fit$local_results$residual, dat$y - predict(fit))
  expect_true(all(is.finite(predict(fit))))
  expect_equal(fit$diagnostics$rmse, sqrt(mean((dat$y - predict(fit))^2)))
  expect_equal(fit$diagnostics$mae, mean(abs(dat$y - predict(fit))))
  expect_equal(fit$diagnostics$r2,
               1 - sum((dat$y - predict(fit))^2) /
                 sum((dat$y - mean(dat$y))^2))
  expect_equal(diagnostics(fit), fit$diagnostics)
  expect_equal(fit$diagnostics$coverage, 1)
  expect_equal(fit$diagnostics$score_coverage, 1)
  expect_equal(fit$fold_diagnostics$n_training, rep(24, 3))
  expect_equal(fit$fold_diagnostics$n_focal, rep(12, 3))
  expect_equal(fit$fold_diagnostics$fold, unique(folds))
  expect_length(fit$local_models, 36)
  expect_equal(vapply(fit$local_models, `[[`, integer(1), "focal_index"), 1:36)
  expect_true(all(vapply(fit$local_models, function(m) {
    inherits(m$ranger_model, "ranger")
  }, logical(1))))
  expect_output(print(fit), "Folds: 3")
  for (label in unique(folds)) {
    test <- which(folds == label)
    train <- which(folds != label)
    manual <- do.call(fit_gwrf, c(list(
      formula = y ~ x1 + x2, data = dat[train, , drop = FALSE],
      coords = xy[train, , drop = FALSE],
      newdata = dat[test, c("x1", "x2"), drop = FALSE],
      newcoords = xy[test, , drop = FALSE]), args))
    expect_equal(predict(fit)[test], predict(manual), tolerance = 1e-12)
    expect_equal(fit$local_results$local_bandwidth[test],
                 manual$local_results$local_bandwidth)
    expect_equal(fit$local_results$n_local[test], manual$local_results$n_local)
  }
})

test_that("held-out response changes cannot affect predictions for that fold", {
  xy <- cbind(1:30, 0)
  dat <- data.frame(x1 = sin(1:30), y = cos(1:30))
  folds <- rep(1:3, each = 10)
  run <- function(d) {
    cv_gwrf(y ~ ., d, xy, folds, bandwidth = 14, kernel = "gaussian",
            num.trees = 12, seed = 42, verbose = FALSE,
            importance = "none", num.threads = 1L)
  }
  original <- run(dat)
  test <- which(folds == 2L)
  changed <- dat
  changed$y[test] <- changed$y[test] + 1e6
  modified <- run(changed)
  expect_true(all(is.finite(predict(original)[test])))
  expect_equal(predict(original)[test], predict(modified)[test], tolerance = 1e-12)
  expect_equal(modified$local_results$observed[test], changed$y[test])
  expect_equal(modified$local_results$residual[test] -
                 original$local_results$residual[test], rep(1e6, length(test)))
  expect_null(original$local_models)
})

test_that("unsupported validation targets are retained and counted", {
  xy <- cbind(1:24, 0)
  dat <- data.frame(y = 1:24, x = 1:24)
  cv <- cv_gwrf(y ~ x, dat, xy, rep(1:2, each = 12),
                bandwidth = 0.1, adaptive = FALSE, num.trees = 5,
                verbose = FALSE, importance = "none", num.threads = 1L)
  expect_equal(nrow(cv$local_results), 24L)
  expect_true(all(is.na(predict(cv))))
  expect_true(all(cv$local_results$n_local == 0L))
  expect_equal(cv$diagnostics$n_focal, 24L)
  expect_equal(cv$diagnostics$n_scored, 0L)
  expect_equal(cv$diagnostics$n_predicted, 0L)
  expect_equal(cv$diagnostics$coverage, 0)
  expect_equal(cv$diagnostics$score_coverage, 0)
  expect_true(all(is.na(unlist(cv$diagnostics[c("rmse", "mae", "r2")]))))
  expect_true(all(cv$fold_diagnostics$coverage == 0))
})

test_that("location grouping prevents leakage and retains repeated training rows", {
  loc <- rep(1:12, each = 3)
  dat <- data.frame(y = sin(1:36), x = cos(1:36), site = letters[loc])
  xy <- cbind(loc, 0)
  folds <- rep(1:3, each = 12)
  run <- function(f, id = "site", coords = xy) {
    cv_gwrf(y ~ x, dat, coords, f, bandwidth = 5, neighbor_unit = "location",
            location_id = id, kernel = "gaussian", num.trees = 10,
            seed = 11, verbose = FALSE, importance = "none", num.threads = 1L)
  }
  cv <- run(folds)
  expect_true(all(is.finite(predict(cv))))
  expect_equal(cv$local_results$n_local, rep(15, 36))
  expect_equal(predict(cv), predict(run(folds, dat$site)), tolerance = 1e-12)
  bad <- folds
  bad[1] <- 2L
  expect_error(run(bad), "same fold")
  expect_error(run(folds, NULL), "location_id is required")
  invalid_xy <- xy
  invalid_xy[1, 1] <- -1
  expect_error(run(folds, coords = invalid_xy), "one coordinate pair")
  expect_error(cv_gwrf(y ~ x, dat, xy, bad, bandwidth = 15),
               "Identical coordinates")
  allowed <- cv_gwrf(y ~ x, dat, xy, bad, bandwidth = 15,
                     allow_colocated = TRUE, kernel = "gaussian",
                     num.trees = 5, seed = 11, verbose = FALSE,
                     importance = "none", num.threads = 1L)
  expect_true(all(is.finite(predict(allowed))))
})

test_that("CV metrics use finite observed-predicted pairs and explicit coverage", {
  d <- gwrf_cv_metrics(c(1, 2, NA, 4), c(2, 2, 3, NA))
  expect_equal(d$rmse, sqrt(1 / 2))
  expect_equal(d$mae, 0.5)
  expect_equal(d$r2, -1)
  expect_equal(d$n_predicted, 3L)
  expect_equal(d$n_scored, 2L)
  expect_equal(d$coverage, 0.75)
  expect_equal(d$score_coverage, 0.5)
  expect_true(is.na(gwrf_cv_metrics(c(2, 2), c(2, 3))$r2))
})

test_that("cross-validation rejects invalid and ambiguous input", {
  dat <- data.frame(y = 1:24, x = 1:24)
  xy <- cbind(1:24, 0)
  folds <- rep(1:2, each = 12)
  expect_error(cv_gwrf(y ~ x, dat, xy, 1:2, 10), "one nonmissing label")
  expect_error(cv_gwrf(y ~ x, dat, xy, rep(1, 24), 10), "two distinct")
  expect_error(cv_gwrf(y ~ x, dat, xy, c(NA, folds[-1]), 10), "nonmissing")
  expect_error(cv_gwrf(y ~ x, dat, xy, folds, 1.5), "integer")
  expect_error(cv_gwrf(log(y) ~ x, dat, xy, folds, 10), "response column by name")
  expect_error(cv_gwrf(y ~ y + x, dat, xy, folds, 10), "response cannot")
  expect_error(cv_gwrf(y ~ unknown, dat, xy, folds, 10), "columns of data")
  expect_error(cv_gwrf(y ~ x, dat, xy[-1, , drop = FALSE], folds, 10),
               "coordinates per data row")
})

test_that("parallel CV matches serial CV", {
  skip_on_os("windows")
  xy <- cbind(1:24, 0)
  dat <- data.frame(y = sin(1:24), x = cos(1:24))
  args <- list(formula = y ~ x, data = dat, coords = xy,
               folds = rep(1:2, each = 12), bandwidth = 12,
               kernel = "gaussian", num.trees = 10, seed = 42,
               importance = "none", verbose = FALSE, num.threads = 1L)
  a <- do.call(cv_gwrf, c(args, list(n_workers = 1L)))
  b <- do.call(cv_gwrf, c(args, list(n_workers = 2L)))
  expect_true(all(is.finite(predict(a))))
  expect_equal(a$local_results, b$local_results, tolerance = 1e-12)
  expect_equal(a$diagnostics, b$diagnostics, tolerance = 1e-12)
})
