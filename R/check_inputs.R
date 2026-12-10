#' Validate inputs for GWRF fitting
#'
#' @param formula A model formula.
#' @param data A data frame.
#' @param coords Numeric matrix or data frame with 2 columns.
#'
#' @return Invisibly TRUE if checks pass.
#' @keywords internal
check_gwrf_inputs <- function(formula, data, coords) {
  if (!inherits(formula, "formula")) {
    stop("formula must be a valid model formula.")
  }
  if (!is.data.frame(data)) {
    stop("data must be a data frame.")
  }

  coords <- as.matrix(coords)
  if (!is.numeric(coords) || ncol(coords) != 2) {
    stop("coords must be numeric with exactly 2 columns.")
  }
  if (nrow(coords) != nrow(data)) {
    stop("coords and data must have the same number of rows.")
  }

  mf <- model.frame(formula, data = data, na.action = stats::na.pass)
  if (nrow(mf) != nrow(data)) {
    stop("model.frame row count does not match data.")
  }

  response <- model.response(mf)
  if (!is.numeric(response)) {
    stop("Version 1 supports numeric regression responses only.")
  }

  invisible(TRUE)
}

# Independent prediction uses a named, numeric response column and predictors
# drawn only from the supplied training data. In particular, a held-out
# response must never become a required predictor through an explicit RHS.
gwrf_independent_terms <- function(formula, data) {
  if (!inherits(formula, "formula") || length(formula) != 3L ||
      !is.name(formula[[2L]])) {
    stop("formula must specify a single response column by name.")
  }
  if (!is.data.frame(data) || anyDuplicated(names(data))) {
    stop("Training data must be a data frame with unique column names.")
  }
  response_name <- as.character(formula[[2L]])
  if (!response_name %in% names(data) ||
      !is.numeric(data[[response_name]]) || !is.null(dim(data[[response_name]]))) {
    stop("The response must be a numeric data column.")
  }
  if (response_name %in% all.vars(formula[[3L]])) {
    stop("The response cannot also be a predictor.")
  }
  model_terms <- stats::terms(formula, data = data)
  predictor_vars <- all.vars(attr(stats::delete.response(model_terms), "variables"))
  if (response_name %in% predictor_vars) {
    stop("The response cannot also be a predictor.")
  }
  if (!all(predictor_vars %in% names(data))) {
    stop("All model variables must be columns of data.")
  }
  model_terms
}
