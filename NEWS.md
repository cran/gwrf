# gwrf 0.2.1

* Clarified return-value documentation for the spatial cross-validation
  print methods and added executable examples.
* No changes to model estimation or prediction behavior.

# gwrf 0.2.0

## New features

* `build_neighbors()` accepts independent focal coordinates through
  `focal_coords`.
* `fit_local_rf()` supports independent target predictors and coordinates;
  `fit_gwrf()` supports batch prediction through `newdata` and `newcoords`,
  including parallel focal fitting and location-based neighborhoods.
* `cv_gwrf()` performs cross-validation with supplied fold assignments,
  fitting each held-out location using training observations from other
  folds only. Returns pooled and fold-specific error metrics and coverage.
* `cv_gwrf_repeated()` evaluates multiple supplied fold configurations and
  reports individual-repeat, pooled and ensemble diagnostics, together with
  location-level prediction variability and repeat coverage.
* Optional neighborhood diagnostics report selected and usable training
  support, weight concentration, nearest training distance, directional
  imbalance, and geometry-only reference comparisons during cross-validation.
* Optional `max_distance` and `min_neighbors` constraints limit adaptive
  neighborhood expansion and require a minimum number of usable neighborhood
  units, respectively. Unsupported locations return missing predictions;
  constraints are not guaranteed to improve accuracy or remove fold artifacts.

## Reliability and compatibility

* Spatial cross-validation rejects split location identifiers and, by default,
  identical coordinates assigned to different folds. It does not create folds
  or guarantee spatial independence beyond the supplied validation design.
* Independent prediction and cross-validation validate response, predictor
  and coordinate inputs. `predict()` extractors reject new target inputs
  rather than silently returning cached predictions for other locations.
* Existing unconstrained indexed fitting, kernel defaults and row- or
  location-based neighborhood behavior are retained for valid existing inputs.
* Expanded regression tests, help files, examples and a spatial
  cross-validation vignette.

# gwrf 0.1.1

* Initial CRAN release: geographically weighted random forest regression with
  fixed and adaptive neighborhoods, row- and location-based spatial weighting,
  local predictions and variable importance.
