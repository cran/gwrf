test_that("repeated CV agrees with separate single-configuration fits", {
  xy <- as.matrix(expand.grid(x = 1:5, y = 1:6))
  dat <- data.frame(y = sin(seq_len(30)), x = cos(seq_len(30)))
  folds <- list(horizontal = ceiling(xy[, 2] / 2),
                vertical = ifelse(xy[, 1] <= 2, 1, 2))
  args <- list(formula = y ~ x, data = dat, coords = xy, bandwidth = 15,
               kernel = "gaussian", num.trees = 5, importance = "none",
               num.threads = 1L, seed = 42, verbose = FALSE,
               neighborhood_diagnostics = TRUE)
  repeated <- do.call(cv_gwrf_repeated, c(args, list(folds = folds)))
  a <- do.call(cv_gwrf, c(args, list(folds = folds[[1L]])))
  b <- do.call(cv_gwrf, c(args, list(folds = folds[[2L]])))
  expect_s3_class(repeated, "gwrf_cv_repeated")
  expect_equal(repeated$n_repeats, 2L)
  expect_equal(repeated$local_results$repeat_id, rep(names(folds), each = 30))
  expect_equal(repeated$local_results$focal_index, rep(1:30, times = 2))
  expect_equal(repeated$local_results[1:30, names(a$local_results)], a$local_results)
  expect_equal(repeated$local_results[31:60, names(b$local_results)], b$local_results)
  expect_equal(repeated$repeat_diagnostics$rmse,
               c(a$diagnostics$rmse, b$diagnostics$rmse))
  expect_equal(repeated$repeat_diagnostics$n_folds, c(3L, 2L))
  expect_equal(nrow(repeated$fold_diagnostics), 5L)
  expect_equal(repeated$fold_diagnostics$repeat_id, rep(names(folds), c(3, 2)))
  preds <- cbind(predict(a), predict(b))
  expect_true(all(is.finite(preds)))
  expect_equal(predict(repeated), rowMeans(preds))
  expect_equal(repeated$location_results$prediction_sd, apply(preds, 1, stats::sd))
  expect_equal(repeated$location_results$repeat_coverage, rep(1, 30))
  expect_equal(repeated$location_results$n_predicted_repeats, rep(2, 30))
  expect_equal(repeated$location_results$residual, dat$y - rowMeans(preds))
  expect_equal(repeated$diagnostics$n_focal, 60L)
  expect_equal(repeated$diagnostics$rmse, sqrt(mean((rep(dat$y, 2) - c(preds))^2)))
  expect_equal(repeated$ensemble_diagnostics$rmse, sqrt(mean((dat$y - rowMeans(preds))^2)))
  expect_equal(diagnostics(repeated), repeated$diagnostics)
  expect_null(repeated$local_models)
  expect_output(print(repeated), "Repeats: 2")
})

test_that("repeated CV supports matrix and data-frame folds and retains models on request", {
  xy <- cbind(1:24, 0)
  dat <- data.frame(y = sin(1:24), x = cos(1:24))
  f <- cbind(a = rep(1:2, each = 12), b = rep(1:2, times = 12))
  args <- list(formula = y ~ x, data = dat, coords = xy, bandwidth = 12,
               kernel = "gaussian", num.trees = 5, importance = "none",
               num.threads = 1L, seed = 42, verbose = FALSE)
  a <- do.call(cv_gwrf_repeated, c(args, list(folds = f, keep_local_models = TRUE)))
  b <- do.call(cv_gwrf_repeated, c(args, list(folds = as.data.frame(f))))
  expect_equal(a$local_results, b$local_results)
  expect_equal(names(a$local_models), c("a", "b"))
  expect_length(a$local_models$a, 24)
  expect_s3_class(a$local_models$a[[1]]$ranger_model, "ranger")
  expect_equal(b$folds, list(a = as.character(f[, 1]), b = as.character(f[, 2])))
  expect_null(b$local_models)
})

test_that("unsupported repeat targets remain visible and are not treated as zero predictions", {
  xy <- cbind(1:40, 0)
  dat <- data.frame(y = sin(1:40), x = cos(1:40))
  f <- list(strips = rep(1:2, each = 20), alternating = rep(1:2, times = 20))
  fit <- cv_gwrf_repeated(y ~ x, dat, xy, f, bandwidth = 15,
                          kernel = "gaussian", max_distance = 12,
                          min_neighbors = 10, num.trees = 5,
                          importance = "none", num.threads = 1L,
                          seed = 42, verbose = FALSE)
  p <- matrix(fit$local_results$prediction, ncol = 2)
  count <- rowSums(is.finite(p))
  expect_true(any(count == 1))
  expect_true(any(count == 2))
  expect_equal(fit$location_results$n_predicted_repeats, count)
  expect_equal(fit$location_results$repeat_coverage, count / 2)
  expect_true(all(is.na(fit$location_results$prediction_sd[count < 2])))
  expect_equal(fit$diagnostics$coverage, mean(is.finite(p)))
  expect_equal(fit$ensemble_diagnostics$coverage, mean(count > 0))
  expect_equal(predict(fit)[count > 0], rowMeans(p, na.rm = TRUE)[count > 0])
  none <- cv_gwrf_repeated(y ~ x, dat, xy, f, bandwidth = 0.1,
                           adaptive = FALSE, num.trees = 5,
                           importance = "none", verbose = FALSE,
                           num.threads = 1L)
  expect_true(all(is.na(predict(none))))
  expect_true(all(is.na(none$location_results$prediction_sd)))
  expect_equal(none$diagnostics$coverage, 0)
  expect_equal(none$ensemble_diagnostics$coverage, 0)
  expect_true(is.na(none$diagnostics$rmse))
})

test_that("repeat inputs are checked and location leakage rules are preserved", {
  xy <- cbind(rep(1:12, each = 2), 0)
  dat <- data.frame(y = 1:24, x = cos(1:24), id = rep(1:12, each = 2))
  f <- rep(1:2, each = 12)
  run <- function(folds) cv_gwrf_repeated(y ~ x, dat, xy, folds, bandwidth = 6,
                                           location_id = "id", neighbor_unit = "location",
                                           num.trees = 5, importance = "none",
                                           verbose = FALSE, num.threads = 1L)
  expect_error(run(f), "at least two repeat")
  expect_error(run(list(f, f[-1])), "one nonmissing fold label")
  expect_error(run(list(f, rep(1, 24))), "two distinct")
  expect_error(run(list(a = f, a = f)), "unique and nonempty")
  bad <- f
  bad[1] <- 2L
  expect_error(run(list(invalid = bad, valid = f)), "Repeat 'invalid'.*same fold")
})
