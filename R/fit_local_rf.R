#' Fit one local random forest
#'
#' @param data Data frame containing response and predictors.
#' @param formula Model formula.
#' @param coords Numeric matrix/data frame with 2 columns.
#' @param focal_index Integer index of the focal observation in `data`.
#'   Omit this when supplying `focal_coords` and `newdata`.
#' @param bandwidth Adaptive k or fixed distance threshold.
#' @param adaptive Logical; adaptive or fixed neighborhood.
#' @param kernel Kernel type.
#' @param num.trees Number of trees for ranger.
#' @param mtry Number of variables tried at each split.
#' @param min.node.size Minimum node size for ranger.
#' @param importance Importance type passed to ranger.
#' @param use_case_weights Logical; whether to pass kernel weights to ranger.
#' @param seed Optional random seed.
#' @param keep_model Logical; whether to retain fitted ranger model.
#' @param neighbor_unit Character string indicating whether neighborhoods are
#'   defined using individual data rows (\code{"row"}) or unique spatial
#'   locations (\code{"location"}).
#' @param location_id Optional vector identifying the spatial location
#'   associated with each observation. Required when
#'   \code{neighbor_unit = "location"}.
#' @param num.threads Optional positive integer giving the number of threads
#'   used by \code{ranger::ranger()} for this local random forest. If
#'   \code{NULL}, the \code{ranger} default is used.
#' @param focal_coords Optional numeric vector of length two giving the
#'   coordinates of an independent prediction location. Supply together
#'   with `newdata`, instead of `focal_index`.
#' @param newdata Optional one-row data frame of predictors at the independent
#'   prediction location, with unique column names. A response value is not
#'   required or used. Independent prediction requires a single named numeric
#'   response column and predictors from the supplied training data.
#'
#' @param neighborhood_diagnostics Logical; return local neighborhood and
#'   case-weight diagnostics. See [cv_gwrf()] for their interpretation.
#' @param max_distance Optional positive finite maximum adaptive radius, in
#'   coordinate units. See [build_neighbors()].
#' @param min_neighbors Optional minimum number of usable neighborhood units
#'   (rows or unique locations). A unit is usable if it contains at least one
#'   complete row with positive case weight (any complete row if unweighted).
#'   This is additional to the existing minimum of 10 complete training rows.
#'
#' @details In independent prediction mode, `data` and `coords` must contain
#'   only eligible training observations. The local forest is centered on
#'   `focal_coords` and predicts at `newdata`. The returned focal index, observed
#'   response and residual are `NA`. As in indexed fitting, neighborhoods with
#'   fewer than 10 complete training rows return missing predictions. Independent
#'   weighted fits also return missing predictions if all complete-row weights
#'   are zero. If either constraint is supplied, unsupported fits return missing
#'   predictions and `constraint_diagnostics` gives the uncapped radius,
#'   whether it was capped, usable neighbor count and fit status. Coordinates use the same Euclidean distance units as `coords`.
#'
#' @return A named list containing the results for one focal local random
#' forest:
#' \describe{
#'   \item{focal_index}{Integer index of the focal observation, or `NA`
#'   for an independent prediction location.}
#'   \item{observed}{Observed response at the indexed focal observation,
#'   or `NA` for an independent prediction location.}
#'   \item{prediction}{Prediction from the local random forest for the focal
#'   observation.}
#'   \item{residual}{Observed minus predicted response for the indexed focal
#'   observation, or `NA` for an independent prediction location.}
#'   \item{n_local}{Number of complete observations used to fit the local
#'   random forest.}
#'   \item{local_bandwidth}{Realized spatial bandwidth of the local
#'   neighborhood.}
#'   \item{variable_importance}{Named numeric vector of local variable
#'   importance values, or `NA` when importance cannot be calculated.}
#'   \item{ranger_model}{The fitted `ranger` model when `keep_model = TRUE`;
#'   otherwise `NULL`.}
#'   \item{neighborhood_diagnostics}{Optional named list describing the
#'   selected neighborhood and complete-row case weights.}
#' }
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
#' local_fit <- fit_local_rf(
#'   data = dat,
#'   formula = y ~ x1 + x2,
#'   coords = coords,
#'   focal_index = 10,
#'   bandwidth = 12,
#'   adaptive = TRUE,
#'   num.trees = 10,
#'   seed = 1
#' )
#'
#' local_fit$prediction
#' @export
fit_local_rf <- function(
    data,
    formula,
    coords,
    focal_index = NULL,
    bandwidth,
    adaptive = TRUE,
    kernel = "bisquare",
    num.trees = 500,
    mtry = NULL,
    min.node.size = 5,
    importance = "permutation",
    use_case_weights = TRUE,
    seed = NULL,
    keep_model = FALSE,
    neighbor_unit = "row",
    location_id = NULL,
    num.threads = NULL,
    focal_coords = NULL,
    newdata = NULL,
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
  external_focal <- !is.null(focal_coords) || !is.null(newdata)

  if (external_focal) {
    if (!is.null(focal_index)) {
      stop("Supply focal_index or focal_coords and newdata, not both.")
    }
    if (is.null(focal_coords) || is.null(newdata)) {
      stop("focal_coords and newdata must be supplied together.")
    }
    if (!is.data.frame(newdata) || nrow(newdata) != 1L ||
        anyDuplicated(names(newdata))) {
      stop("newdata must be a one-row data frame with unique column names.")
    }
    if (!is.data.frame(data) || nrow(data) != nrow(as.matrix(coords))) {
      stop("Training data must be a data frame with one row per coordinate.")
    }
    # Expand a dot formula using training data only and reject response reuse.
    model_terms <- gwrf_independent_terms(formula, data)
    predictor_vars <- all.vars(attr(stats::delete.response(model_terms),
                                    "variables"))
    missing_predictors <- setdiff(predictor_vars, names(newdata))
    if (length(missing_predictors) > 0L) {
      stop("newdata is missing predictors: ",
           paste(missing_predictors, collapse = ", "))
    }
  }

  if (!is.null(seed)) {
    set.seed(seed)
  }

  nb <- build_neighbors(
    coords = coords,
    focal_index = focal_index,
    bandwidth = bandwidth,
    adaptive = adaptive,
    neighbor_unit = neighbor_unit,
    location_id = location_id,
    focal_coords = focal_coords,
    max_distance = max_distance
  )

  idx <- nb$neighbor_index
  local_data <- data[idx, , drop = FALSE]

  local_weights <- kernel_weights(
    distances = nb$distances,
    bandwidth = max(nb$local_bandwidth, .Machine$double.eps),
    kernel = kernel
  )

  # Ensure the indexed training focal point has nonzero weight.
  if (!external_focal && focal_index %in% idx) {
    focal_local_pos <- match(focal_index, idx)
    local_weights[focal_local_pos] <- max(local_weights[focal_local_pos], 1)
  }

  # Remove rows with missing model terms
  model_vars <- if (external_focal) {
    all.vars(attr(model_terms, "variables"))
  } else {
    all.vars(formula)
  }

  keep_rows <- complete.cases(local_data[, model_vars, drop = FALSE])

  local_data_complete <- local_data[keep_rows, , drop = FALSE]
  local_weights_complete <- local_weights[keep_rows]

  support <- if (neighborhood_diagnostics) {
    gwrf_local_support(nb, coords, focal_index, focal_coords, location_id,
                       keep_rows, local_weights_complete, use_case_weights)
  } else NULL


  constraint_info <- NULL
  if (constrained) {
    usable <- if (use_case_weights) local_weights_complete > 0 else
      rep(TRUE, nrow(local_data_complete))
    n_usable <- if (nb$neighbor_unit == "location") {
      length(unique(location_id[idx[keep_rows][usable]]))
    } else {
      sum(usable)
    }
    status <- if (nrow(local_data_complete) < 10L) {
      "insufficient_complete_rows"
    } else if (n_usable == 0L) {
      "no_positive_weights"
    } else if (!is.null(min_neighbors) && n_usable < min_neighbors) {
      "insufficient_usable_neighbors"
    } else "ok"
    constraint_info <- list(
      unconstrained_bandwidth = if (is.null(max_distance)) nb$local_bandwidth else
        nb$unconstrained_bandwidth,
      bandwidth_capped = isTRUE(nb$bandwidth_capped),
      n_usable_neighbors = n_usable,
      fit_status = status
    )
  }

  # Preserve the indexed-fit minimum. An external compact-kernel neighborhood
  # can have no positive weights if all available rows lie at its boundary.
  if (nrow(local_data_complete) < 10 ||
      (external_focal && use_case_weights && !any(local_weights_complete > 0)) ||
      (constrained && constraint_info$fit_status != "ok")) {
    out <- list(
      focal_index = if (external_focal) NA_integer_ else focal_index,
      observed = NA_real_,
      prediction = NA_real_,
      residual = NA_real_,
      n_local = nrow(local_data_complete),
      local_bandwidth = nb$local_bandwidth,
      variable_importance = NA,
      ranger_model = NULL
    )
    if (neighborhood_diagnostics) out$neighborhood_diagnostics <- support
    if (constrained) out$constraint_diagnostics <- constraint_info
    return(out)
  }

  if (is.null(mtry)) {
    predictor_names <- if (external_focal) {
      attr(model_terms, "term.labels")
    } else {
      attr(stats::terms(formula), "term.labels")
    }
    mtry <- max(1, floor(sqrt(length(predictor_names))))
  }

  ranger_args <- list(
    formula = formula,
    data = local_data_complete,
    num.trees = num.trees,
    mtry = mtry,
    min.node.size = min.node.size,
    importance = importance,
    write.forest = TRUE,
    keep.inbag = FALSE,
    respect.unordered.factors = "order"
  )

  if (!is.null(num.threads)) {
    ranger_args$num.threads <- as.integer(num.threads)
  }

  if (use_case_weights) {
    ranger_args$case.weights <- local_weights_complete
  }

  fit <- do.call(ranger::ranger, ranger_args)

  if (external_focal) {
    # Do not evaluate the response in the prediction data.
    pred <- if (is.null(num.threads)) {
      predict(fit, data = newdata)$predictions
    } else {
      predict(fit, data = newdata, num.threads = num.threads)$predictions
    }
    observed <- NA_real_
    residual <- NA_real_
  } else {
    focal_row <- data[focal_index, , drop = FALSE]
    pred <- predict(fit, data = focal_row)$predictions
    observed <- model.response(model.frame(formula, data = focal_row))
    residual <- observed - pred
  }

  vi <- fit$variable.importance
  if (is.null(vi)) {
    vi <- NA
  }

  out <- list(
    focal_index = if (external_focal) NA_integer_ else focal_index,
    observed = as.numeric(observed),
    prediction = as.numeric(pred),
    residual = as.numeric(residual),
    n_local = nrow(local_data_complete),
    local_bandwidth = nb$local_bandwidth,
    variable_importance = vi,
    ranger_model = if (keep_model) fit else NULL
  )
  if (neighborhood_diagnostics) out$neighborhood_diagnostics <- support
  if (constrained) out$constraint_diagnostics <- constraint_info
  out
}
