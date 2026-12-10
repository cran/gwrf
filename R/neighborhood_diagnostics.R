# Summarize the selected neighborhood and the actual complete-row case weights.
# These quantities are computed before forest fitting, including failed fits.
gwrf_local_support <- function(nb, coords, focal_index, focal_coords,
                               location_id, keep_rows, weights,
                               use_case_weights) {
  coords <- as.matrix(coords)
  idx <- nb$neighbor_index
  n_units <- if (nb$neighbor_unit == "location") {
    length(nb$neighbor_location_id)
  } else {
    length(idx)
  }
  if (nb$neighbor_unit == "location") {
    # Use the same representative coordinates as build_neighbors().
    ids <- as.character(location_id)
    representative <- match(ids[idx], ids)
    if (is.null(focal_coords)) {
      focal_coords <- coords[match(ids[focal_index], ids), ]
    }
  } else {
    representative <- idx
    if (is.null(focal_coords)) focal_coords <- coords[focal_index, ]
  }
  w <- if (use_case_weights) weights else rep(1, sum(keep_rows))
  positive <- w > 0 & is.finite(w)
  ess <- 0
  imbalance <- NA_real_
  if (any(positive)) {
    # Scaling avoids underflow when all positive weights are very small.
    w <- w[positive] / max(w[positive])
    ess <- sum(w)^2 / sum(w^2)
    xy <- coords[representative[keep_rows][positive], , drop = FALSE]
    dx <- xy[, 1L] - focal_coords[1L]
    dy <- xy[, 2L] - focal_coords[2L]
    d <- sqrt(dx^2 + dy^2)
    off_center <- d > 0 & is.finite(d)
    if (any(off_center)) {
      u <- w[off_center]
      u <- u / sum(u)
      imbalance <- min(1, sqrt(sum(u * dx[off_center] / d[off_center])^2 +
                               sum(u * dy[off_center] / d[off_center])^2))
    }
  }
  distances <- nb$all_distances[is.finite(nb$all_distances)]
  list(n_neighbor_units = n_units,
       n_neighbor_rows = length(idx),
       n_positive_weight = sum(positive),
       effective_sample_size = ess,
       nearest_train_distance = if (length(distances)) min(distances) else NA_real_,
       directional_imbalance = imbalance)
}

# Geometry-only reference: full candidate set, including the target's own row
# or location, before a fold is removed. It is never used to fit a forest.
gwrf_cv_reference <- function(coords, target, fold_id, bandwidth, adaptive,
                              neighbor_unit, location_id, local_bandwidth,
                              max_distance = NULL) {
  ref <- build_neighbors(coords = coords, focal_coords = coords[target, ],
                         bandwidth = bandwidth, adaptive = adaptive,
                         neighbor_unit = neighbor_unit, location_id = location_id,
                         max_distance = max_distance)
  if (neighbor_unit == "location") {
    reference_units <- ref$neighbor_location_id
    # CV validates that all rows of a location belong to the same fold.
    unit_rows <- match(reference_units, location_id)
  } else {
    unit_rows <- ref$neighbor_index
  }
  n_units <- length(unit_rows)
  h <- ref$local_bandwidth
  list(reference_bandwidth = h,
       reference_n_units = n_units,
       bandwidth_inflation = if (is.finite(h) && h > 0) local_bandwidth / h else NA_real_,
       neighbor_retention = if (n_units > 0L) {
         mean(fold_id[unit_rows] != fold_id[target])
       } else NA_real_)
}
