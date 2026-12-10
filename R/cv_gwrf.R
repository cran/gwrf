#' Cross-validate Geographically Weighted Random Forests
#'
#' Fit independent local forests at held-out observations using supplied fold
#' assignments. Each fold is excluded in its entirety from training.
#'
#' @param formula A regression formula with a single numeric response column.
#'   Predictor variables must be columns of `data`.
#' @param data A data frame containing responses and predictors.
#' @param coords Finite numeric matrix or data frame with two columns and one
#'   row per observation. Distances are Euclidean in the supplied units.
#' @param folds Vector of fold labels, one per row of `data`, with at least two
#'   distinct nonmissing labels. The caller defines the validation design.
#' @param bandwidth Positive bandwidth (integer neighbor count when adaptive).
#' @param adaptive Logical; use adaptive rather than fixed-distance neighborhoods.
#' @param kernel Spatial weighting kernel passed to [fit_gwrf()].
#' @param neighbor_unit Define neighborhoods by rows or unique locations.
#' @param location_id Optional location identifier vector or column name in
#'   `data`. Required for location-based neighborhoods. If supplied, all rows
#'   of an identifier must belong to the same fold, even in row-based mode.
#'   For location-based neighborhoods each identifier must map to one
#'   coordinate pair.
#' @param num.trees Number of trees per local forest.
#' @param mtry Number of candidate predictors at each split.
#' @param min.node.size Minimum node size.
#' @param importance Variable importance method passed to `ranger`.
#' @param use_case_weights Logical; use spatial kernel case weights.
#' @param seed Optional random seed passed to each local fit.
#' @param verbose Logical; display fold and focal-fitting progress.
#' @param n_workers Number of parallel focal workers (Unix-like systems only
#'   for values greater than one).
#' @param num.threads Number of threads per forest; see [fit_gwrf()].
#' @param keep_local_models Logical; retain each held-out local fit and its
#'   forest in original data-row order. This can increase memory use.
#' @param allow_colocated Logical; allow identical coordinates in different
#'   folds. Defaults to `FALSE` to protect spatial holdouts. Set to `TRUE`
#'   only for a validation target that permits colocated training and test
#'   rows. The location-identifier grouping rule still applies.
#'
#' @param neighborhood_diagnostics Logical; append local neighborhood
#'   and geometry-only reference diagnostics to `local_results`. Default
#'   `FALSE` avoids the additional computations.
#' @param max_distance Optional positive finite maximum adaptive radius, in
#'   coordinate units. See [build_neighbors()].
#' @param min_neighbors Optional minimum number of usable neighborhood units
#'   (rows or unique locations). A unit is usable if it contains at least one
#'   complete row with positive case weight (any complete row if unweighted).
#'   This is additional to the existing minimum of 10 complete training rows.
#'
#' @details
#' Only eligible training rows are supplied to [fit_gwrf()] in each fold.
#' The response column is removed from the held-out prediction data; observed
#' responses are used only to score predictions. The fold labels are kept
#' separate from the model inputs. Do not include fold identifiers, target
#' leakage variables, or predictors preprocessed using held-out responses in
#' the model. Hyperparameters are fixed across folds; tuning or response-based
#' preprocessing requires a separate, training-only procedure (and nested
#' validation when assessing a tuned model).
#'
#' This function does not generate spatial folds, choose a block size or
#' guarantee independence beyond the separation imposed by the supplied folds.
#' Insufficient local neighborhoods can yield missing predictions. Overall and
#' fold-specific errors use finite observed/predicted pairs only, and coverage
#' is reported so failures are not silently excluded. R-squared is
#' one minus the residual sum of squares divided by the total sum of squares
#' of the scored observations, and is missing if the denominator is zero.
#' The overall metrics are pooled across held-out rows, not averaged across
#' folds. Local variable importance is not a regression coefficient.
#'
#' With `neighborhood_diagnostics = TRUE`, the following quantities are
#' calculated before fitting the forest, even when a prediction fails:
#' `n_neighbor_units` and `n_neighbor_rows` count selected units and rows
#' before complete-case filtering; `n_positive_weight` counts complete rows
#' with positive case weights (all complete rows in unweighted mode).
#' `effective_sample_size` is the Kish weight-concentration measure
#' (sum(w)^2 / sum(w^2)), zero for no positive weights; it is not an estimate
#' of the number of spatially independent observations or forest in-bag size.
#' `nearest_train_distance` is the distance to the nearest eligible candidate,
#' irrespective of neighborhood selection, missing data or case weights.
#' `directional_imbalance` is the length of the case-weighted mean unit
#' direction vector from the focal point to complete, positive-weight,
#' noncoincident training rows. It ranges from zero (balanced resultant) to
#' one (all in the same direction), and is missing without directional
#' information. Opposing directions can cancel even in highly anisotropic
#' neighborhoods. These weight-based quantities are row-weighted, including
#' repeated observations in location-based neighborhoods.
#'
#' The full candidate coordinate set (including the focal row or location)
#' defines a geometry-only reference neighborhood using the same settings.
#' `reference_bandwidth` and `reference_n_units` describe that neighborhood;
#' `bandwidth_inflation` is the ratio of CV to reference bandwidth, missing
#' for a zero reference bandwidth. Fixed bandwidths have a ratio of one,
#' even when a holdout leaves no eligible neighbors. `neighbor_retention`
#' is the fraction of reference units not in the held-out fold, irrespective
#' of missing data or weights (missing for an empty reference neighborhood).
#' These comparisons use no response values and do not influence predictions.
#' If a maximum distance is supplied, the reference also uses that cap.
#' `unconstrained_bandwidth` reports the CV radius before capping.
#' With either constraint active, `bandwidth_capped`, `n_usable_neighbors`
#' and `fit_status` are reported even when neighborhood diagnostics are off.
#' Unsupported locations return missing predictions, not extrapolated fits.
#' Compare coverage as well as errors when evaluating constraints; a lower
#' error among fewer predicted locations is not necessarily an improvement.
#'
#' @return An object of class `gwrf_cv`, containing `local_results` (a tibble
#'   with one row per original observation, fold label, original focal index,
#'   observed response, independent prediction, residual, local sample size,
#'   realized bandwidth, coordinates and available variable importance),
#'   `diagnostics` (pooled RMSE, MAE, R-squared, counts and coverage),
#'   `fold_diagnostics` (the corresponding statistics and training counts by
#'   fold), `folds` (character labels in input order), and optional
#'   `local_models`. The latter is a list of local-fit results, indexed by
#'   original row. `coverage` is the fraction of all target rows with finite
#'   predictions; `score_coverage` is the fraction with finite prediction and
#'   observed response. `predict()` and `diagnostics()` extract the pooled
#'   prediction vector and overall diagnostics, respectively.
#'   The `print()` method displays a summary of the cross-validation
#'   results and returns the input `gwrf_cv` object invisibly.
#'
#' @examples
#' set.seed(1)
#' coords <- as.matrix(expand.grid(x = 1:6, y = 1:6))
#' dat <- data.frame(x1 = rnorm(36))
#' dat$y <- 2 * dat$x1 + rnorm(36)
#' fit <- cv_gwrf(y ~ x1, dat, coords,
#'                folds = ceiling(coords[, 2] / 2), bandwidth = 15,
#'                num.trees = 10, importance = "none", seed = 1,
#'                verbose = FALSE, num.threads = 1L)
#' fit$fold_diagnostics
#' print(fit)
#' @export
cv_gwrf <- function(
    formula, data, coords, folds, bandwidth,
    adaptive = TRUE, kernel = "bisquare",
    neighbor_unit = c("row", "location"), location_id = NULL,
    num.trees = 500, mtry = NULL, min.node.size = 5,
    importance = "permutation", use_case_weights = TRUE,
    seed = NULL, verbose = TRUE, n_workers = 1L, num.threads = NULL,
    keep_local_models = FALSE, allow_colocated = FALSE,
    neighborhood_diagnostics = FALSE,
    max_distance = NULL,
    min_neighbors = NULL
) {
  gwrf_check_constraints(max_distance, min_neighbors, adaptive, bandwidth)
  if (!is.logical(neighborhood_diagnostics) ||
      length(neighborhood_diagnostics) != 1L || is.na(neighborhood_diagnostics)) {
    stop("neighborhood_diagnostics must be TRUE or FALSE.")
  }
  if (!inherits(formula, "formula") || length(formula) != 3L ||
      !is.name(formula[[2L]])) {
    stop("formula must specify a single response column by name.")
  }
  if (!is.data.frame(data) || nrow(data) < 2L || anyDuplicated(names(data))) {
    stop("data must contain at least two rows and unique column names.")
  }
  n <- nrow(data)
  coords <- as.matrix(coords)
  if (!is.numeric(coords) || ncol(coords) != 2L || nrow(coords) != n ||
      any(!is.finite(coords))) {
    stop("coords must contain two finite numeric coordinates per data row.")
  }
  response_name <- as.character(formula[[2L]])
  if (!response_name %in% names(data) ||
      !is.numeric(data[[response_name]]) || !is.null(dim(data[[response_name]]))) {
    stop("The response must be a numeric data column.")
  }
  if (response_name %in% all.vars(formula[[3L]])) {
    stop("The response cannot also be a predictor.")
  }
  predictor_vars <- all.vars(attr(stats::delete.response(
    stats::terms(formula, data = data)), "variables"))
  if (response_name %in% predictor_vars) {
    stop("The response cannot also be a predictor.")
  }
  if (!all(predictor_vars %in% names(data))) {
    stop("All model variables must be columns of data.")
  }
  if (!(is.numeric(folds) || is.character(folds) || is.factor(folds)) ||
      !is.null(dim(folds)) || length(folds) != n || anyNA(folds) ||
      (is.numeric(folds) && any(!is.finite(folds)))) {
    stop("folds must contain one nonmissing label per data row.")
  }
  fold_id <- as.character(folds)
  if (any(!nzchar(fold_id)) || length(unique(fold_id)) < 2L) {
    stop("folds must contain at least two distinct, nonempty labels.")
  }
  if (!is.logical(allow_colocated) || length(allow_colocated) != 1L ||
      is.na(allow_colocated)) {
    stop("allow_colocated must be TRUE or FALSE.")
  }
  if (!is.logical(keep_local_models) || length(keep_local_models) != 1L ||
      is.na(keep_local_models)) {
    stop("keep_local_models must be TRUE or FALSE.")
  }
  if (!is.logical(adaptive) || length(adaptive) != 1L || is.na(adaptive)) {
    stop("adaptive must be TRUE or FALSE.")
  }
  if (!is.numeric(bandwidth) || length(bandwidth) != 1L ||
      !is.finite(bandwidth) || bandwidth <= 0 ||
      (adaptive && bandwidth %% 1 != 0)) {
    stop("bandwidth must be finite and positive (integer if adaptive).")
  }
  neighbor_unit <- match.arg(neighbor_unit)
  ids <- NULL
  if (!is.null(location_id)) {
    if (is.character(location_id) && length(location_id) == 1L &&
        isTRUE(location_id == response_name)) {
      stop("The response cannot be used as a location_id column.")
    }
    ids <- if (is.character(location_id) && length(location_id) == 1L &&
               location_id %in% names(data)) data[[location_id]] else location_id
    if (!is.atomic(ids) || !is.null(dim(ids)) || length(ids) != n || anyNA(ids)) {
      stop("location_id must identify every data row without missing values.")
    }
    ids <- as.character(ids)
    if (anyDuplicated(unique(data.frame(id = ids, fold = fold_id))$id)) {
      stop("All rows of a location_id must belong to the same fold.")
    }
    if (neighbor_unit == "location" &&
        anyDuplicated(unique(data.frame(id = ids, x = coords[, 1L],
                                        y = coords[, 2L]))$id)) {
      stop("Each location_id must map to one coordinate pair.")
    }
  } else if (neighbor_unit == "location") {
    stop("location_id is required for location-based neighborhoods.")
  }
  if (!allow_colocated) {
    xy <- data.frame(x = coords[, 1L], y = coords[, 2L])
    if (nrow(unique(data.frame(xy, fold = fold_id))) > nrow(unique(xy))) {
      stop("Identical coordinates occur in different folds; group them or ",
           "explicitly set allow_colocated = TRUE.")
    }
  }

  labels <- unique(fold_id)
  observed <- data[[response_name]]
  predictor_columns <- setdiff(names(data), response_name)
  fold_results <- vector("list", length(labels))
  fold_metrics <- vector("list", length(labels))
  local_models <- if (keep_local_models) vector("list", n) else NULL

  for (j in seq_along(labels)) {
    test <- which(fold_id == labels[j])
    train <- which(fold_id != labels[j])
    if (verbose) {
      message("Fold ", j, "/", length(labels), " (", labels[j], "): ",
              length(train), " training, ", length(test), " validation rows.")
    }
    fit <- fit_gwrf(
      formula = formula, data = data[train, , drop = FALSE],
      coords = coords[train, , drop = FALSE], bandwidth = bandwidth,
      adaptive = adaptive, kernel = kernel, neighbor_unit = neighbor_unit,
      location_id = if (neighbor_unit == "location") ids[train] else NULL,
      num.trees = num.trees, mtry = mtry, min.node.size = min.node.size,
      importance = importance, use_case_weights = use_case_weights,
      seed = seed, verbose = verbose, n_workers = n_workers,
      num.threads = num.threads, keep_local_models = keep_local_models,
      newdata = data[test, predictor_columns, drop = FALSE],
      newcoords = coords[test, , drop = FALSE],
      neighborhood_diagnostics = neighborhood_diagnostics,
      max_distance = max_distance, min_neighbors = min_neighbors
    )
    result <- fit$local_results
    if (neighborhood_diagnostics) {
      reference <- lapply(seq_along(test), function(i) {
        gwrf_cv_reference(coords, test[i], fold_id, bandwidth, adaptive,
                          neighbor_unit, ids, result$local_bandwidth[i],
                          max_distance = max_distance)
      })
      result <- dplyr::bind_cols(result, dplyr::bind_rows(reference))
    }
    result$focal_index <- test
    result$fold <- rep(labels[j], length(test))
    result$observed <- observed[test]
    result$residual <- result$observed - result$prediction
    fold_results[[j]] <- result
    fold_metrics[[j]] <- c(list(fold = labels[j], n_training = length(train)),
                          gwrf_cv_metrics(result$observed, result$prediction))
    if (keep_local_models) {
      for (i in seq_along(test)) {
        fit$local_models[[i]]$focal_index <- test[i]
      }
      local_models[test] <- fit$local_models
    }
  }

  result <- dplyr::bind_rows(fold_results)
  result <- result[order(result$focal_index), , drop = FALSE]
  result <- result[, c("focal_index", "fold", setdiff(names(result),
                               c("focal_index", "fold"))), drop = FALSE]
  out <- list(
    call = match.call(), formula = formula, folds = fold_id,
    bandwidth = bandwidth, adaptive = adaptive, kernel = kernel,
    neighbor_unit = neighbor_unit, local_results = result,
    diagnostics = gwrf_cv_metrics(result$observed, result$prediction),
    fold_diagnostics = dplyr::bind_rows(fold_metrics),
    local_models = local_models
  )
  if (!is.null(max_distance) || !is.null(min_neighbors)) {
    out$constraints <- list(max_distance = max_distance, min_neighbors = min_neighbors)
  }
  class(out) <- "gwrf_cv"
  out
}

# Pooled and fold metrics use exactly the same finite-pair denominator.
gwrf_cv_metrics <- function(observed, prediction) {
  n <- length(observed)
  predicted <- is.finite(prediction)
  scored <- is.finite(observed) & predicted
  n_predicted <- sum(predicted)
  n_scored <- sum(scored)
  rmse <- mae <- r2 <- NA_real_
  if (n_scored > 0L) {
    actual <- observed[scored]
    errors <- actual - prediction[scored]
    rmse <- sqrt(mean(errors^2))
    mae <- mean(abs(errors))
    ss_tot <- sum((actual - mean(actual))^2)
    if (ss_tot > 0 && is.finite(ss_tot)) {
      r2 <- 1 - sum(errors^2) / ss_tot
    }
  }
  list(rmse = rmse, mae = mae, r2 = r2, n_focal = n,
       n_predicted = n_predicted, n_scored = n_scored,
       coverage = n_predicted / n, score_coverage = n_scored / n)
}

#' @rdname cv_gwrf
#' @param object A `gwrf_cv` object.
#' @param newdata,newcoords Not supported by the prediction extractor. Use
#'   [fit_gwrf()] to fit new local forests at independent prediction locations.
#' @param ... Unused.
#' @export
predict.gwrf_cv <- function(object, newdata = NULL, newcoords = NULL, ...) {
  gwrf_check_prediction_targets(newdata, newcoords)
  object$local_results$prediction
}

#' @rdname cv_gwrf
#' @export
diagnostics.gwrf_cv <- function(object, ...) {
  object$diagnostics
}

#' @rdname cv_gwrf
#' @param x A `gwrf_cv` object.
#' @export
print.gwrf_cv <- function(x, ...) {
  cat("Geographically Weighted Random Forest cross-validation\n")
  cat("Folds:", nrow(x$fold_diagnostics), "\n")
  d <- x$diagnostics
  cat("Predicted:", d$n_predicted, "/", d$n_focal, "\n")
  cat("Scored:", d$n_scored, "/", d$n_focal, "\n")
  cat("RMSE:", round(d$rmse, 4), " MAE:", round(d$mae, 4),
      " R^2:", round(d$r2, 4), "\n")
  invisible(x)
}
