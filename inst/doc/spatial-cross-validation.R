## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>",
                      fig.width = 6, fig.height = 3.5)
library(gwrf)

## ----data---------------------------------------------------------------------
set.seed(42)
coords <- as.matrix(expand.grid(x = 1:10, y = 1:10))
dat <- data.frame(x1 = rnorm(nrow(coords)), x2 = runif(nrow(coords)))
beta <- 1 + coords[, 2] / 10
dat$y <- beta * dat$x1 - dat$x2 + rnorm(nrow(dat), sd = 0.25)

# Five contiguous folds along each of two orientations.
folds_h <- ceiling(coords[, 2] / 2)
folds_v <- ceiling(coords[, 1] / 2)

## ----fold-plot, fig.cap="Two illustrative spatial fold configurations."-------
old_par <- par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
cols <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#999999")
plot(coords, col = cols[folds_h], pch = 19, asp = 1,
     xlab = "x", ylab = "y", main = "Horizontal folds")
plot(coords, col = cols[folds_v], pch = 19, asp = 1,
     xlab = "x", ylab = "y", main = "Vertical folds")
par(old_par)

## ----independent--------------------------------------------------------------
held <- folds_h == 1
independent <- fit_gwrf(
  y ~ x1 + x2,
  data = dat[!held, , drop = FALSE],
  coords = coords[!held, , drop = FALSE],
  newdata = dat[held, c("x1", "x2"), drop = FALSE],
  newcoords = coords[held, , drop = FALSE],
  bandwidth = 40, num.trees = 30, importance = "none",
  seed = 123, verbose = FALSE, num.threads = 1L
)
head(predict(independent))

## ----cv-----------------------------------------------------------------------
cv <- cv_gwrf(
  y ~ x1 + x2, data = dat, coords = coords, folds = folds_h,
  bandwidth = 40, num.trees = 30, importance = "none",
  neighborhood_diagnostics = TRUE,
  seed = 123, verbose = FALSE, num.threads = 1L
)
diagnostics(cv)
cv$fold_diagnostics
head(cv$local_results[, c("focal_index", "fold", "observed",
                         "prediction", "residual", "local_bandwidth")])

## ----diagnostic-table---------------------------------------------------------
head(cv$local_results[, c("reference_bandwidth", "local_bandwidth",
                         "bandwidth_inflation", "neighbor_retention",
                         "nearest_train_distance", "effective_sample_size",
                         "directional_imbalance", "n_positive_weight")])

## ----diagnostic-maps, fig.cap="Example response residuals and realized bandwidth inflation."----
old_par <- par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
r <- cv$local_results
image(1:10, 1:10, matrix(r$residual, nrow = 10),
      col = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(30),
      zlim = c(-1, 1) * max(abs(r$residual), na.rm = TRUE),
      xlab = "x", ylab = "y", main = "Response residual", asp = 1)
image(1:10, 1:10, matrix(r$bandwidth_inflation, nrow = 10),
      col = colorRampPalette(c("#FFFFCC", "#D95F0E"))(30),
      xlab = "x", ylab = "y", main = "Bandwidth inflation", asp = 1)
par(old_par)

## ----constrained--------------------------------------------------------------
capped <- cv_gwrf(
  y ~ x1 + x2, data = dat, coords = coords, folds = folds_h,
  bandwidth = 40, max_distance = 4, min_neighbors = 12,
  neighborhood_diagnostics = TRUE,
  num.trees = 30, importance = "none",
  seed = 123, verbose = FALSE, num.threads = 1L
)
diagnostics(capped)
table(capped$local_results$fit_status)

## ----common-locations---------------------------------------------------------
common <- is.finite(cv$local_results$observed) &
  is.finite(predict(cv)) & is.finite(predict(capped))
rmse_common <- function(pred) {
  if (!any(common)) return(NA_real_)
  sqrt(mean((dat$y[common] - pred[common])^2))
}
data.frame(
  model = c("Unconstrained", "Constrained"),
  coverage = c(diagnostics(cv)$coverage, diagnostics(capped)$coverage),
  n_common = sum(common),
  rmse_common = c(rmse_common(predict(cv)), rmse_common(predict(capped)))
)

## ----repeated-----------------------------------------------------------------
repeated <- cv_gwrf_repeated(
  y ~ x1 + x2, data = dat, coords = coords,
  folds = list(horizontal = folds_h, vertical = folds_v),
  bandwidth = 40, num.trees = 30, importance = "none",
  seed = 123, verbose = FALSE, num.threads = 1L
)
repeated$repeat_diagnostics
head(repeated$location_results)

