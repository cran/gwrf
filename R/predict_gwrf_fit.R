#' Return local predictions
#'
#' @param object A gwrf_fit object.
#' @param newdata,newcoords Not supported by this extractor. Use [fit_gwrf()]
#'   to fit new local forests at independent prediction locations.
#' @param ... Unused.
#'
#' @return A numeric vector containing the fitted local prediction for each
#' focal observation or independent prediction location represented in
#' `object$local_results`, in the same order as the rows of that table.
#' To fit new local forests at independent locations, use `fit_gwrf()`
#' with `newdata` and `newcoords`. This method does not refit models.
#'
#' @examples
#' example_fit <- structure(
#'   list(
#'     local_results = data.frame(
#'       prediction = c(1.2, 2.1, 2.8)
#'     )
#'   ),
#'   class = "gwrf_fit"
#' )
#'
#' predict(example_fit)
#' @export
predict.gwrf_fit <- function(object, newdata = NULL, newcoords = NULL, ...) {
  gwrf_check_prediction_targets(newdata, newcoords)
  object$local_results$prediction
}

# These methods extract cached predictions; they do not train new forests.
gwrf_check_prediction_targets <- function(newdata, newcoords) {
  if (!is.null(newdata) || !is.null(newcoords)) {
    stop("This method only retrieves existing predictions; use fit_gwrf() ",
         "with newdata and newcoords to fit at new locations.", call. = FALSE)
  }
  invisible(TRUE)
}
