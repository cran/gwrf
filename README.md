# gwrf: Geographically Weighted Random Forests

`gwrf` fits geographically weighted random forests for numeric regression
responses using local spatial neighborhoods and the `ranger` random forest
engine. It is designed for studying spatial variation in predictive
relationships and making predictions from geographically localized training data.

## Installation

```r
install.packages("gwrf")
```

The spatial cross-validation and independent prediction examples below require
version 0.2.0 or later. Check your installed version with
`packageVersion("gwrf")`. Development versions are available from the
[GitHub repository](https://github.com/hac-lab/gwrf).

## Features

- Fixed-distance or adaptive nearest-neighbor neighborhoods.
- Bisquare, Gaussian and tricube spatial kernels, with optional case weights.
- Row-based or unique-location neighborhoods, including repeated observations
  at the same location (e.g., spatial panel data).
- Local predictions and variable importance, with optional retention of local
  forest models.
- Independent prediction locations and user-defined spatial cross-validation.
- Optional diagnostics of neighborhood disruption and constrained adaptive
  neighborhoods.
- Repeated cross-validation using multiple fold configurations.
- Parallel focal model fitting on Unix-like systems.

## Quick start

The following synthetic example uses a regular grid with a spatially varying
predictor-response relationship. Coordinates and data rows must be aligned.
Distances are Euclidean; use an appropriate projected coordinate system for
real geographic data, with distances expressed in its units.

```r
library(gwrf)
set.seed(42)

coords <- as.matrix(expand.grid(x = 1:10, y = 1:10))
dat <- data.frame(x1 = rnorm(nrow(coords)), x2 = runif(nrow(coords)))
dat$y <- (1 + coords[, 2] / 10) * dat$x1 - dat$x2 +
  rnorm(nrow(dat), sd = 0.25)

fit <- fit_gwrf(
  y ~ x1 + x2, data = dat, coords = coords,
  bandwidth = 40, num.trees = 50,
  seed = 123, verbose = FALSE, num.threads = 1L
)
head(fit$local_results)
```

These fitted predictions use neighborhoods drawn from the input data and are
not independent validation predictions. Variable importance is not a local
regression coefficient or a causal effect.

## Prediction at independent locations (0.2.0+)

Supply eligible training observations in `data` and `coords`, and the target
predictors and coordinates in `newdata` and `newcoords`. A new local forest is
fitted at each target location. No response is required in `newdata`.

```r
pred <- fit_gwrf(
  y ~ x1 + x2, data = dat, coords = coords,
  newdata = data.frame(x1 = c(0.5, -0.5), x2 = c(0.2, 0.8)),
  newcoords = rbind(c(5.5, 5.5), c(8.5, 3.5)),
  bandwidth = 40, num.trees = 50, importance = "none",
  seed = 123, verbose = FALSE, num.threads = 1L
)
predict(pred)
```

`predict()` extracts predictions already calculated by `fit_gwrf()`; it does
not fit additional forests. To predict at other locations, call `fit_gwrf()`
again with the appropriate target data and coordinates.

## Spatial cross-validation (0.2.0+)

Provide a vector of fold labels in the original data-row order. Here, five
horizontal strips serve as an illustrative holdout design, not a recommended
choice of block size for all applications. The function excludes every row in
the validation fold before constructing local training neighborhoods.

```r
folds_h <- ceiling(coords[, 2] / 2)
cv <- cv_gwrf(
  y ~ x1 + x2, data = dat, coords = coords, folds = folds_h,
  bandwidth = 40, num.trees = 50, importance = "none",
  neighborhood_diagnostics = TRUE,
  seed = 123, verbose = FALSE, num.threads = 1L
)

diagnostics(cv)
cv$fold_diagnostics
head(cv$local_results[, c("fold", "prediction", "residual",
                         "local_bandwidth", "bandwidth_inflation",
                         "neighbor_retention")])
```

The optional diagnostics describe realized bandwidths, reference-neighbor
retention, distance to the nearest eligible training observation, spatial
weight concentration, and directional imbalance. They can help identify where
spatial holdouts disrupt local neighborhoods. They do not establish the cause
of a prediction error or guarantee that the fold design is appropriate.

`max_distance` optionally caps adaptive neighborhood expansion, and
`min_neighbors` requires a minimum number of usable rows or unique locations.
These options may reduce prediction coverage and do not guarantee improved
accuracy or removal of fold-aligned artifacts. They are disabled by default.

## Repeated cross-validation (0.2.0+)

```r
folds_v <- ceiling(coords[, 1] / 2)
rep_cv <- cv_gwrf_repeated(
  y ~ x1 + x2, data = dat, coords = coords,
  folds = list(horizontal = folds_h, vertical = folds_v),
  bandwidth = 40, num.trees = 50, importance = "none",
  seed = 123, verbose = FALSE, num.threads = 1L
)
rep_cv$repeat_diagnostics
head(rep_cv$location_results)
```

Choose fold geometries and separation distances to match the prediction task.
For repeated observations, keep all rows of a location in the same spatial
fold; use `location_id` when supplying location identifiers. Tune model
hyperparameters and perform response-based preprocessing using training data
only. Assess tuned models with an independent outer validation design.
Always report prediction coverage alongside error metrics. The standard
deviation of predictions across configurations measures sensitivity to those
configurations, not a formal uncertainty interval.

See `vignette("spatial-cross-validation", package = "gwrf")` for a worked
example, diagnostic interpretation and a coverage-aware constraint comparison.
See `?fit_gwrf`, `?cv_gwrf` and `?cv_gwrf_repeated` for complete arguments
and return values.

## Parallel fitting

Use `n_workers > 1` on Unix-like systems to fit focal models concurrently.
When doing so, `num.threads = 1L` avoids oversubscription from nested
parallelism. Sequential focal fitting (`n_workers = 1L`) is supported on
Windows and other platforms.

## References and issues

- Georganos et al. (2021), geographic random forests:
  <https://doi.org/10.1080/10106049.2019.1595177>.
- Wright and Ziegler (2017), `ranger`:
  <https://doi.org/10.18637/jss.v077.i01>.

Report reproducible issues at <https://github.com/hac-lab/gwrf/issues>.

License: MIT.
