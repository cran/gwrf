#' Fit a Geographically Weighted Random Forest
#'
#' Fits a separate random-forest model for each focal observation or spatial
#' location using observations selected from a geographically defined local
#' neighborhood. Neighborhoods may be defined using individual data rows or
#' unique spatial locations, allowing the function to support repeated
#' observations at the same location, including spatial panel data.
#'
#' @param formula A model formula specifying the response and predictor
#'   variables.
#' @param data A data frame containing the response, predictors, and any
#'   location identifiers used in the model.
#' @param coords A numeric matrix or data frame with two columns containing
#'   the spatial coordinates associated with the rows of \code{data}.
#' @param bandwidth A positive numeric value defining the local neighborhood.
#'   When \code{adaptive = TRUE}, this is the number of neighboring rows or
#'   unique spatial locations included in each local neighborhood. When
#'   \code{adaptive = FALSE}, this is a fixed distance threshold expressed in
#'   the units of \code{coords}.
#' @param adaptive Logical. If \code{TRUE}, adaptive neighborhoods are defined
#'   using the nearest observations or unique locations. If \code{FALSE},
#'   fixed-distance neighborhoods are used.
#' @param kernel Character string specifying the spatial weighting kernel.
#'   The default is \code{"bisquare"}.
#' @param neighbor_unit Character string indicating whether neighborhoods are
#'   defined using individual data rows (\code{"row"}) or unique spatial
#'   locations (\code{"location"}).
#' @param location_id Optional vector identifying the spatial location
#'   associated with each observation. Required when
#'   \code{neighbor_unit = "location"}. All eligible observations associated
#'   with selected neighboring locations are retained for local model fitting.
#' @param num.trees Number of trees grown in each local random forest.
#' @param mtry Number of predictor variables randomly sampled as candidates at
#'   each split. If \code{NULL}, the value is determined by
#'   \code{ranger::ranger()}.
#' @param min.node.size Minimum terminal-node size used by each local random
#'   forest.
#' @param importance Character string specifying the variable-importance
#'   method passed to \code{ranger::ranger()}. The default is
#'   \code{"permutation"}.
#' @param use_case_weights Logical indicating whether spatial kernel weights
#'   are supplied to the local random forest as case weights.
#' @param focal_indices Optional integer vector identifying the focal
#'   observations for which local models should be fitted. If \code{NULL},
#'   local models are fitted for all eligible focal observations.
#' @param keep_local_models Logical indicating whether fitted local
#'   \code{ranger} model objects are retained in the returned object.
#' @param seed Optional integer random seed used for reproducible local
#'   random-forest fitting.
#' @param verbose Logical indicating whether progress messages are displayed
#'   during model fitting.
#' @param n_workers Positive integer giving the number of focal models to fit
#'   concurrently. The default is \code{1}, which fits focal models
#'   sequentially. Values greater than 1 use fork-based parallel processing
#'   and are currently supported only on Unix-like systems.
#' @param num.threads Optional positive integer giving the number of threads
#'   used by \code{ranger::ranger()} within each focal model. If \code{NULL},
#'   the \code{ranger} default is used for sequential fitting. When
#'   \code{n_workers > 1} and \code{num.threads = NULL}, this is automatically
#'   set to 1 to avoid nested parallelism.
#' @param newdata Optional nonempty data frame of predictors at independent
#'   prediction locations. Supply together with `newcoords`, instead of
#'   `focal_indices`. Column names must be unique. Response values, if present,
#'   are not used. Independent prediction requires a single named numeric
#'   response column and predictors from the supplied training data.
#' @param newcoords Optional finite numeric matrix or data frame with two
#'   columns and one row per row of `newdata`, in the coordinate system of
#'   `coords`.
#'
#' @param neighborhood_diagnostics Logical; append local neighborhood and
#'   case-weight diagnostics to `local_results`. See [cv_gwrf()].
#'
#' @param max_distance Optional positive finite maximum adaptive radius, in
#'   coordinate units. See [build_neighbors()].
#' @param min_neighbors Optional minimum number of usable neighborhood units
#'   (rows or unique locations). A unit is usable if it contains at least one
#'   complete row with positive case weight (any complete row if unweighted).
#'   This is additional to the existing minimum of 10 complete training rows.
#'
#' @details
#' For each focal observation, the function constructs a spatial neighborhood,
#' fits a local random forest using the observations contained in that
#' neighborhood, and returns the focal prediction and predictor-importance
#' values. When \code{neighbor_unit = "location"}, adaptive bandwidth refers to
#' the number of nearest unique spatial locations rather than the number of
#' individual rows. This prevents repeated observations from the same location
#' from being treated as separate spatial neighbors.
#'
#' When `newdata` and `newcoords` are supplied, `data` and `coords` contain
#' eligible training observations only. One local forest is fitted for each
#' row of `newdata`, centered on its corresponding `newcoords` row. No response
#' from `newdata` is used for fitting or scoring. The caller must exclude
#' held-out observations from the training inputs when validating a model.
#' The same serial and parallel fitting options apply in both modes.
#'
#' Spatial weights are determined by the selected kernel and the distances
#' between the focal location and neighboring observations or locations.
#' Variable importance describes predictive reliance within each fitted local
#' forest and does not indicate effect direction, statistical significance, or
#' causality.
#'
#' Focal models can be fitted in parallel by setting \code{n_workers > 1}.
#' Parallelization occurs across focal locations rather than within individual
#' random forests. To avoid oversubscribing available processors, each local
#' \code{ranger} fit should generally use a single thread when multiple focal
#' workers are active.
#'
#' @return An object of class `"gwrf_fit"`. The object is a named list
#' containing the model call and specification, input data and coordinates,
#' neighborhood and random-forest settings, local model results, optional
#' fitted local models, and model diagnostics.
#'
#' The `local_results` component is a tibble with one row per fitted focal
#' observation and columns for the focal index, observed response, local
#' prediction, residual, local sample size, realized bandwidth, coordinates,
#' and, when available, local variable-importance values prefixed with
#' `"vi_"`.
#'
#' The `diagnostics` component is a list containing overall RMSE, MAE,
#' R-squared, and the number of focal models requested.
#' In independent prediction mode, `focal_index` indexes rows of `newdata`,
#' the `x` and `y` columns are prediction coordinates, and observed responses,
#' residuals and response-based diagnostics are `NA`. The returned object
#' also contains `prediction_mode = "independent"` and `newcoords`.
#' Insufficient neighborhoods may produce missing predictions.
#' `predict()` retrieves the predictions in their original target-row order.
#'
#' @examples
#' set.seed(1)
#'
#' n <- 20
#' dat <- data.frame(
#'   y = rnorm(n),
#'   x1 = rnorm(n),
#'   x2 = runif(n)
#' )
#' coords <- cbind(seq_len(n), rep(0, n))
#'
#' fit <- fit_gwrf(
#'   y ~ x1 + x2,
#'   data = dat,
#'   coords = coords,
#'   bandwidth = 12,
#'   adaptive = TRUE,
#'   num.trees = 10,
#'   focal_indices = 1:3,
#'   seed = 1,
#'   verbose = FALSE
#' )
#'
#' fit
#' fit$local_results
#'
#' @seealso \code{\link[ranger]{ranger}}
#'
#' @export

fit_gwrf <- function(
    formula,
    data,
    coords,
    bandwidth,
    adaptive = TRUE,
    kernel = "bisquare",
    neighbor_unit = c("row", "location"),
    location_id = NULL,
    num.trees = 500,
    mtry = NULL,
    min.node.size = 5,
    importance = "permutation",
    use_case_weights = TRUE,
    focal_indices = NULL,
    keep_local_models = FALSE,
    seed = NULL,
    verbose = TRUE,
    n_workers = 1L,
    num.threads = NULL,
    newdata = NULL,
    newcoords = NULL,
    neighborhood_diagnostics = FALSE,
    max_distance = NULL,
    min_neighbors = NULL
) {
  gwrf_check_constraints(max_distance, min_neighbors, adaptive, bandwidth)
  constrained <- !is.null(max_distance) || !is.null(min_neighbors)
  if (!is.logical(neighborhood_diagnostics) ||
      length(neighborhood_diagnostics) != 1L || is.na(neighborhood_diagnostics)) {
    stop("neighborhood_diagnostics must be TRUE or FALSE.")
  }
  external_focal <- !is.null(newdata) || !is.null(newcoords)
  if (external_focal) {
    model_terms <- gwrf_independent_terms(formula, data)
  }
  check_gwrf_inputs(formula, data, coords)

  if (external_focal) {
    if (is.null(newdata) || is.null(newcoords)) {
      stop("newdata and newcoords must be supplied together.")
    }
    if (!is.null(focal_indices)) {
      stop("Supply focal_indices or newdata and newcoords, not both.")
    }
    if (!is.data.frame(newdata) || nrow(newdata) == 0L ||
        anyDuplicated(names(newdata))) {
      stop("newdata must be a nonempty data frame with unique column names.")
    }
    newcoords <- as.matrix(newcoords)
    if (!is.numeric(newcoords) || ncol(newcoords) != 2L ||
        nrow(newcoords) != nrow(newdata) || any(!is.finite(newcoords))) {
      stop("newcoords must contain two finite numeric coordinates per row of newdata.")
    }
    if (nrow(data) == 0L || any(!is.finite(as.matrix(coords)))) {
      stop("Training data and coords must be nonempty with finite coordinates.")
    }
    predictor_vars <- all.vars(attr(stats::delete.response(model_terms),
                                    "variables"))
    missing_predictors <- setdiff(predictor_vars, names(newdata))
    if (length(missing_predictors) > 0L) {
      stop("newdata is missing predictors: ",
           paste(missing_predictors, collapse = ", "))
    }
  }

  if (!is.numeric(n_workers) ||
      length(n_workers) != 1L ||
      is.na(n_workers) ||
      n_workers < 1 ||
      n_workers %% 1 != 0) {
    stop("n_workers must be a positive integer.")
  }

  n_workers <- as.integer(n_workers)

  if (!is.null(num.threads)) {
    if (!is.numeric(num.threads) ||
        length(num.threads) != 1L ||
        is.na(num.threads) ||
        num.threads < 1 ||
        num.threads %% 1 != 0) {
      stop("num.threads must be NULL or a positive integer.")
    }

    num.threads <- as.integer(num.threads)
  }

  # Avoid nested parallelism when fitting focal models in parallel.
  if (n_workers > 1L && is.null(num.threads)) {
    num.threads <- 1L
  }




neighbor_unit <- match.arg(neighbor_unit)

if (neighbor_unit == "location") {
  if (is.null(location_id)) {
    stop("location_id must be supplied when neighbor_unit = 'location'.")
  }

  if (length(location_id) == 1 && is.character(location_id) && location_id %in% names(data)) {
    if (external_focal && location_id == as.character(formula[[2L]])) {
      stop("The response cannot be used as a location_id column.")
    }
    location_id_vec <- data[[location_id]]
  } else {
    location_id_vec <- location_id
  }

  if (length(location_id_vec) != nrow(data)) {
    stop("location_id must be a column name in data or a vector with length nrow(data).")
  }

  if (any(is.na(location_id_vec))) {
    stop("location_id cannot contain NA values.")
  }
} else {
  location_id_vec <- NULL
}


  coords <- as.matrix(coords)

  if (external_focal) {
    focal_indices <- seq_len(nrow(newdata))
  } else if (is.null(focal_indices)) {
    focal_indices <- seq_len(nrow(data))
  }

  runner <- function(i) {
    local_fit <- fit_local_rf(
      data = data,
      formula = formula,
      coords = coords,
      focal_index = if (external_focal) NULL else i,
      bandwidth = bandwidth,
      adaptive = adaptive,
      kernel = kernel,
      num.trees = num.trees,
      mtry = mtry,
      min.node.size = min.node.size,
      importance = importance,
      num.threads = num.threads,
      use_case_weights = use_case_weights,
      seed = seed,
      keep_model = keep_local_models,
      neighbor_unit = neighbor_unit,
      location_id = location_id_vec,
      focal_coords = if (external_focal) newcoords[i, ] else NULL,
      newdata = if (external_focal) newdata[i, , drop = FALSE] else NULL,
      neighborhood_diagnostics = neighborhood_diagnostics,
      max_distance = max_distance, min_neighbors = min_neighbors
    )
    if (external_focal) {
      # Identify the target row in the batch, not a training row.
      local_fit$focal_index <- as.integer(i)
    }
    local_fit
  }

  if (n_workers > 1L) {

    if (.Platform$OS.type == "windows") {
      stop(
        "Parallel focal fitting with n_workers > 1 ",
        "is currently supported only on Unix-like systems."
      )
    }

    if (verbose) {
      message(
        "Fitting ",
        length(focal_indices),
        " focal models using ",
        n_workers,
        " workers and ",
        num.threads,
        " ranger thread(s) per worker."
      )
    }

    local_fits <- parallel::mclapply(
      focal_indices,
      runner,
      mc.cores = n_workers,
      mc.preschedule = TRUE
    )

  } else {

    if (verbose) {
      local_fits <- pbapply::pblapply(focal_indices, runner)
    } else {
      local_fits <- lapply(focal_indices, runner)
    }

  }

  if (external_focal) {
    failed <- vapply(local_fits, inherits, logical(1), what = "try-error")
    if (any(failed)) {
      stop("Independent focal fitting failed at target row ",
           which(failed)[1L], ": ", as.character(local_fits[[which(failed)[1L]]]))
    }
  }

  result_coords <- if (external_focal) newcoords else coords
  local_tbl <- tibble::tibble(
    focal_index = vapply(local_fits, `[[`, integer(1), "focal_index"),
    observed = vapply(local_fits, `[[`, numeric(1), "observed"),
    prediction = vapply(local_fits, `[[`, numeric(1), "prediction"),
    residual = vapply(local_fits, `[[`, numeric(1), "residual"),
    n_local = vapply(local_fits, `[[`, numeric(1), "n_local"),
    local_bandwidth = vapply(local_fits, `[[`, numeric(1), "local_bandwidth"),
    x = result_coords[focal_indices, 1],
    y = result_coords[focal_indices, 2]
  )

  if (neighborhood_diagnostics) {
    support <- dplyr::bind_rows(lapply(local_fits, `[[`, "neighborhood_diagnostics"))
    local_tbl <- dplyr::bind_cols(local_tbl, support)
  }

  if (constrained) {
    constraint_info <- dplyr::bind_rows(lapply(local_fits, `[[`, "constraint_diagnostics"))
    local_tbl <- dplyr::bind_cols(local_tbl, constraint_info)
  }

  vi_list <- lapply(local_fits, `[[`, "variable_importance")
  vi_names <- unique(unlist(lapply(vi_list, names)))
  vi_names <- vi_names[!is.na(vi_names)]

  if (length(vi_names) > 0) {
    vi_df <- do.call(
      rbind,
      lapply(vi_list, function(v) {
        out <- rep(NA_real_, length(vi_names))
        names(out) <- vi_names
        if (!all(is.na(v))) {
          out[names(v)] <- unname(v)
        }
        out
      })
    )
    vi_df <- as.data.frame(vi_df)
    names(vi_df) <- paste0("vi_", names(vi_df))
    local_tbl <- dplyr::bind_cols(local_tbl, vi_df)
  }

  if (external_focal) {
    # Independent prediction does not evaluate or require target responses.
    global_rmse <- global_mae <- global_r2 <- NA_real_
  } else {
    global_rmse <- sqrt(mean((local_tbl$observed - local_tbl$prediction)^2, na.rm = TRUE))
    global_mae <- mean(abs(local_tbl$observed - local_tbl$prediction), na.rm = TRUE)

    ss_res <- sum((local_tbl$observed - local_tbl$prediction)^2, na.rm = TRUE)
    ss_tot <- sum((local_tbl$observed - mean(local_tbl$observed, na.rm = TRUE))^2, na.rm = TRUE)
    global_r2 <- 1 - ss_res / ss_tot
  }

  out <- list(
    call = match.call(),
    formula = formula,
    data = data,
    coords = coords,
    bandwidth = bandwidth,
    adaptive = adaptive,
    kernel = kernel,
    num.trees = num.trees,
    mtry = mtry,
    min.node.size = min.node.size,
    importance = importance,
    use_case_weights = use_case_weights,
    local_results = local_tbl,
    local_models = if (keep_local_models) local_fits else NULL,
    diagnostics = list(
      rmse = global_rmse,
      mae = global_mae,
      r2 = global_r2,
      n_focal = length(focal_indices)
    )
  )

  if (external_focal) {
    out$prediction_mode <- "independent"
    out$newcoords <- newcoords
  }

  if (constrained) {
    out$constraints <- list(max_distance = max_distance, min_neighbors = min_neighbors)
  }

  class(out) <- "gwrf_fit"
  out
}
