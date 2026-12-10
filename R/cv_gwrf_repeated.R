#' Repeat Cross-validation of Geographically Weighted Random Forests
#'
#' Evaluate GWRF under multiple user-supplied fold configurations. Each
#' configuration is evaluated separately by [cv_gwrf()]; predictions never
#' use observations assigned to their own validation fold.
#'
#' @param formula Regression formula; see [cv_gwrf()].
#' @param data Data frame containing responses and predictors.
#' @param coords Two-column numeric coordinates in the same row order as data.
#' @param folds A matrix or data frame with one row per observation and one
#'   column per repeat, or a list of fold-label vectors. At least two repeats
#'   are required. All configurations must use the original data-row order.
#'   Optional unique names identify the repeats.
#' @param bandwidth Neighborhood bandwidth; see [cv_gwrf()].
#' @param ... Additional arguments passed unchanged to [cv_gwrf()], including
#'   kernel, adaptive, location_id, max_distance, min_neighbors,
#'   neighborhood_diagnostics, seed, and parallel fitting settings.
#' @param keep_local_models Logical; retain the local-fit lists from each
#'   repeat. Default FALSE to avoid unnecessary memory consumption.
#' @param verbose Logical; display repeat, fold and focal-fitting progress.
#'
#' @details
#' Fold generation and choice of spatial separation remain the caller's
#' responsibility. Different configurations can have different numbers of
#' folds. Hyperparameters and any supplied seed are held constant across
#' repeats. With a fixed nonzero seed, variation across repeats is not driven
#' by deliberately changing the forest seed. It can still reflect changes
#' in the training neighborhoods, sample sizes, and forest fits.
#'
#' The pooled diagnostics score all finite observed-predicted pairs across
#' repeats (each target can contribute once per repeat). They are not the
#' mean of the repeat-level RMSE or R-squared values. Mean predictions are
#' calculated separately at each target over its finite predictions, and
#' their errors are reported separately as ensemble diagnostics. Prediction
#' standard deviation is the sample standard deviation across finite
#' predictions and is NA when fewer than two are available. A target with no
#' finite predictions has NA for its mean prediction. Missing predictions
#' are counted when calculating coverage. Prediction variability measures
#' sensitivity to the supplied validation designs, not a confidence interval.
#'
#' @return A `gwrf_cv_repeated` object containing `local_results` (all
#'   target-repeat rows with a `repeat_id` column), `repeat_diagnostics`,
#'   `fold_diagnostics`, `location_results` (one row per original observation,
#'   including its mean prediction, prediction SD, and repeat coverage),
#'   `diagnostics` (pooled errors and coverage), `ensemble_diagnostics`
#'   (errors and coverage for mean predictions), `folds` (named fold-label
#'   vectors), and optionally `local_models` (named lists by repeat, indexed
#'   within each repeat by original data row). `predict()` returns the mean
#'   predictions in original row order and `diagnostics()` returns the pooled
#'   metrics. Pooled counts refer to target-repeat pairs, not unique locations.
#'   The `print()` method displays a summary of the repeated
#'   cross-validation results and returns the input
#'   `gwrf_cv_repeated` object invisibly.
#'
#' @examples
#' set.seed(1)
#' xy <- as.matrix(expand.grid(x = 1:6, y = 1:6))
#' dat <- data.frame(x1 = rnorm(nrow(xy)))
#' dat$y <- dat$x1 + rnorm(nrow(xy))
#' f <- list(horizontal = ceiling(xy[, 2] / 2),
#'           vertical = ceiling(xy[, 1] / 2))
#' cv <- cv_gwrf_repeated(y ~ x1, dat, xy, f, bandwidth = 15,
#'                        num.trees = 5, seed = 1, importance = "none",
#'                        num.threads = 1L, verbose = FALSE)
#' cv$repeat_diagnostics
#' print(cv)
#' @export
cv_gwrf_repeated <- function(formula, data, coords, folds, bandwidth, ...,
                             keep_local_models = FALSE, verbose = TRUE) {
  if (!is.data.frame(data) || nrow(data) < 2L) {
    stop("data must contain at least two rows.")
  }
  if (!is.logical(keep_local_models) || length(keep_local_models) != 1L ||
      is.na(keep_local_models)) {
    stop("keep_local_models must be TRUE or FALSE.")
  }
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("verbose must be TRUE or FALSE.")
  }
  n <- nrow(data)
  if (is.matrix(folds)) {
    ids <- colnames(folds)
    folds <- lapply(seq_len(ncol(folds)), function(i) folds[, i])
    names(folds) <- ids
  } else if (is.data.frame(folds)) {
    folds <- as.list(folds)
  }
  if (!is.list(folds) || length(folds) < 2L) {
    stop("folds must supply at least two repeat configurations.")
  }
  ids <- names(folds)
  if (is.null(ids)) ids <- paste0("repeat_", seq_along(folds))
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stop("Repeat names must be unique and nonempty.")
  }
  # Validate all configurations before any potentially expensive fits.
  for (j in seq_along(folds)) {
    f <- folds[[j]]
    if (!(is.numeric(f) || is.character(f) || is.factor(f)) ||
        !is.null(dim(f)) || length(f) != n || anyNA(f) ||
        (is.numeric(f) && any(!is.finite(f)))) {
      stop("Repeat '", ids[j], "' must contain one nonmissing fold label per row.")
    }
    f <- as.character(f)
    if (any(!nzchar(f)) || length(unique(f)) < 2L) {
      stop("Repeat '", ids[j], "' must contain at least two distinct, nonempty fold labels.")
    }
    folds[[j]] <- f
  }
  names(folds) <- ids
  nr <- length(folds)
  results <- repeat_metrics <- fold_metrics <- vector("list", nr)
  models <- if (keep_local_models) stats::setNames(vector("list", nr), ids) else NULL
  predictions <- matrix(NA_real_, nrow = n, ncol = nr)
  for (j in seq_along(folds)) {
    if (verbose) message("Repeat ", j, "/", nr, " (", ids[j], ")")
    cv <- tryCatch(
      cv_gwrf(formula = formula, data = data, coords = coords,
              folds = folds[[j]], bandwidth = bandwidth, ...,
              keep_local_models = keep_local_models, verbose = verbose),
      error = function(e) stop("Repeat '", ids[j], "': ", conditionMessage(e),
                               call. = FALSE)
    )
    result <- cv$local_results
    predictions[, j] <- result$prediction
    result$repeat_id <- ids[j]
    results[[j]] <- result
    repeat_metrics[[j]] <- c(list(repeat_id = ids[j],
                                  n_folds = nrow(cv$fold_diagnostics)),
                             cv$diagnostics)
    cv$fold_diagnostics$repeat_id <- ids[j]
    fold_metrics[[j]] <- cv$fold_diagnostics
    if (keep_local_models) models[[j]] <- cv$local_models
  }
  long <- dplyr::bind_rows(results)
  long <- long[, c("repeat_id", setdiff(names(long), "repeat_id")), drop = FALSE]
  by_fold <- dplyr::bind_rows(fold_metrics)
  by_fold <- by_fold[, c("repeat_id", setdiff(names(by_fold), "repeat_id")), drop = FALSE]
  finite <- is.finite(predictions)
  count <- rowSums(finite)
  predictions[!finite] <- NA_real_
  mean_prediction <- rowMeans(predictions, na.rm = TRUE)
  mean_prediction[count == 0L] <- NA_real_
  prediction_sd <- vapply(seq_len(n), function(i) {
    if (count[i] < 2L) NA_real_ else stats::sd(predictions[i, finite[i, ]])
  }, numeric(1))
  first <- results[[1L]]
  locations <- tibble::tibble(
    focal_index = first$focal_index, x = first$x, y = first$y,
    observed = first$observed, prediction = mean_prediction,
    residual = first$observed - mean_prediction,
    prediction_sd = prediction_sd, n_repeats = nr,
    n_predicted_repeats = count, repeat_coverage = count / nr
  )
  out <- list(
    call = match.call(), formula = formula, folds = folds, n_repeats = nr,
    local_results = long, repeat_diagnostics = dplyr::bind_rows(repeat_metrics),
    fold_diagnostics = by_fold, location_results = locations,
    diagnostics = gwrf_cv_metrics(long$observed, long$prediction),
    ensemble_diagnostics = gwrf_cv_metrics(locations$observed, locations$prediction),
    local_models = models
  )
  class(out) <- "gwrf_cv_repeated"
  out
}

#' @rdname cv_gwrf_repeated
#' @param object A `gwrf_cv_repeated` object.
#' @param newdata,newcoords Not supported by the prediction extractor. Use
#'   [fit_gwrf()] to fit new local forests at independent prediction locations.
#' @export
predict.gwrf_cv_repeated <- function(object, newdata = NULL, newcoords = NULL, ...) {
  gwrf_check_prediction_targets(newdata, newcoords)
  object$location_results$prediction
}

#' @rdname cv_gwrf_repeated
#' @export
diagnostics.gwrf_cv_repeated <- function(object, ...) {
  object$diagnostics
}

#' @rdname cv_gwrf_repeated
#' @param x A `gwrf_cv_repeated` object.
#' @export
print.gwrf_cv_repeated <- function(x, ...) {
  cat("Geographically Weighted Random Forest repeated cross-validation\n")
  cat("Repeats:", x$n_repeats, "\n")
  d <- x$diagnostics
  cat("Predicted target-repeat pairs:", d$n_predicted, "/", d$n_focal, "\n")
  cat("Pooled RMSE:", round(d$rmse, 4), " MAE:", round(d$mae, 4),
      " R^2:", round(d$r2, 4), "\n")
  e <- x$ensemble_diagnostics
  cat("Mean-prediction RMSE:", round(e$rmse, 4), " Coverage:",
      round(e$coverage, 4), "\n")
  invisible(x)
}
