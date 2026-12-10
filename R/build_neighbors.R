#' Build a Spatial Neighborhood
#'
#' Identifies neighboring observations or unique spatial locations for a
#' focal observation or an independent prediction location.
#'
#' @param coords Numeric matrix or data frame containing spatial coordinates.
#' @param focal_index Integer index identifying the focal observation in
#'   `coords`. Supply either `focal_index` or `focal_coords`, not both.
#' @param bandwidth Numeric bandwidth. For adaptive neighborhoods, this is
#'   the number of neighboring rows or unique locations.
#' @param adaptive Logical indicating whether an adaptive neighborhood is used.
#' @param neighbor_unit Character string indicating whether neighborhoods
#'   are defined using individual data rows (`"row"`) or unique spatial
#'   locations (`"location"`).
#' @param location_id Optional vector identifying the spatial location
#'   associated with each observation. Required when
#'   `neighbor_unit = "location"`. Independent or distance-capped
#'   neighborhoods require all rows of an identifier to share one coordinate pair.
#' @param focal_coords Optional finite numeric vector of length two giving
#'   the coordinates of an independent focal location, in the same coordinate
#'   system as `coords`. When supplied, `coords` contains only candidate rows.
#' @param max_distance Optional positive finite maximum adaptive radius in
#'   coordinate units. Only available with `adaptive = TRUE`. At most the
#'   requested number of units are selected, and none beyond this radius.
#'
#' @return A list describing the spatial neighborhood of the focal
#' observation. The list contains:
#' \describe{
#'   \item{neighbor_index}{Integer vector giving the rows of `coords`
#'   included in the local neighborhood.}
#'   \item{distances}{Numeric vector containing the distance from the focal
#'   location to each selected neighboring row.}
#'   \item{local_bandwidth}{Numeric value giving the realized local bandwidth.
#'   For adaptive neighborhoods this is the distance to the most distant
#'   selected neighbor; for fixed neighborhoods it is the supplied bandwidth.}
#'   \item{all_distances}{Numeric vector of distances from the focal location
#'   to all candidate rows or unique locations, depending on `neighbor_unit`.}
#'   \item{neighbor_unit}{Character string indicating whether the neighborhood
#'   was constructed using rows or unique locations.}
#'   \item{neighbor_location_id}{For location-based neighborhoods, the
#'   identifiers of the selected unique locations; `NULL` for row-based
#'   neighborhoods.}
#'   \item{unconstrained_bandwidth, bandwidth_capped}{When `max_distance` is
#'   supplied, the radius before capping and whether it exceeded the cap.}
#' }
#'
#' @examples
#' coords <- matrix(
#'   c(0, 0,
#'     1, 0,
#'     2, 0,
#'     3, 0,
#'     4, 0),
#'   ncol = 2,
#'   byrow = TRUE
#' )
#'
#' build_neighbors(
#'   coords = coords,
#'   focal_index = 3,
#'   bandwidth = 3,
#'   adaptive = TRUE
#' )
#' @export
build_neighbors <- function(
    coords,
    focal_index = NULL,
    bandwidth,
    adaptive = TRUE,
    neighbor_unit = c("row", "location"),
    location_id = NULL,
    focal_coords = NULL,
    max_distance = NULL
) {
  gwrf_check_constraints(max_distance, NULL, adaptive, bandwidth)
  neighbor_unit <- match.arg(neighbor_unit)

  coords <- as.matrix(coords)

  if (!is.numeric(coords) || ncol(coords) != 2) {
    stop("coords must be a numeric matrix/data.frame with exactly 2 columns.")
  }

  external_focal <- !is.null(focal_coords)
  if (!is.null(max_distance) && any(!is.finite(coords))) {
    stop("Distance-capped neighborhoods require finite candidate coordinates.")
  }

  if (external_focal) {
    if (!is.null(focal_index)) {
      stop("Supply either focal_index or focal_coords, not both.")
    }
    if (!is.numeric(focal_coords) || length(focal_coords) != 2L ||
        any(!is.finite(focal_coords))) {
      stop("focal_coords must contain two finite numeric coordinates.")
    }
    if (nrow(coords) == 0L || any(!is.finite(coords))) {
      stop("coords must contain nonempty, finite candidate coordinates.")
    }
    focal_xy <- matrix(as.numeric(focal_coords), nrow = 1L)
  } else {
    if (!is.numeric(focal_index) || length(focal_index) != 1L ||
        !is.finite(focal_index) || focal_index %% 1 != 0 ||
        focal_index < 1 || focal_index > nrow(coords)) {
      stop("focal_index is out of range; supply focal_index or focal_coords.")
    }
  }

  if (!is.numeric(bandwidth) || length(bandwidth) != 1 || is.na(bandwidth) || bandwidth <= 0) {
    stop("bandwidth must be one positive numeric value.")
  }

  if (external_focal && adaptive &&
      (!is.finite(bandwidth) || bandwidth %% 1 != 0)) {
    stop("Adaptive bandwidth must be a positive integer for focal_coords.")
  }

  if (neighbor_unit == "row") {
    if (!external_focal) {
      focal_xy <- coords[focal_index, , drop = FALSE]
    }

    dx <- coords[, 1] - focal_xy[1, 1]
    dy <- coords[, 2] - focal_xy[1, 2]
    distances <- sqrt(dx^2 + dy^2)

    if (adaptive) {
      k <- as.integer(min(bandwidth, nrow(coords)))
      ord <- order(distances)
      neighbor_index <- ord[seq_len(k)]
      local_bandwidth <- max(distances[neighbor_index])
      if (!is.null(max_distance)) {
        unconstrained_bandwidth <- local_bandwidth
        neighbor_index <- neighbor_index[distances[neighbor_index] <= max_distance]
        local_bandwidth <- min(local_bandwidth, max_distance)
      }
    } else {
      neighbor_index <- which(distances <= bandwidth)
      local_bandwidth <- bandwidth
    }

    out <- list(
      neighbor_index = neighbor_index,
      distances = distances[neighbor_index],
      local_bandwidth = local_bandwidth,
      all_distances = distances,
      neighbor_unit = neighbor_unit,
      neighbor_location_id = NULL
    )
    if (!is.null(max_distance)) {
      out$unconstrained_bandwidth <- unconstrained_bandwidth
      out$bandwidth_capped <- unconstrained_bandwidth > max_distance
    }
    return(out)
  }

  if (neighbor_unit == "location") {
    if (is.null(location_id)) {
      stop("location_id is required when neighbor_unit = 'location'.")
    }

    if (length(location_id) != nrow(coords)) {
      stop("location_id must have the same length as the number of rows in coords.")
    }

    location_id <- as.character(location_id)

    if (any(is.na(location_id))) {
      stop("location_id cannot contain NA values.")
    }

    # One coordinate per unique location, preserving first occurrence order
    unique_locations <- unique(location_id)
    first_row_for_location <- match(unique_locations, location_id)
    location_coords <- coords[first_row_for_location, , drop = FALSE]

    # The new independent and distance-capped modes must not silently assign
    # a distant observation the coordinates (and weight) of another row.
    if (external_focal || !is.null(max_distance)) {
      representative <- match(location_id, unique_locations)
      if (any(coords[, 1L] != location_coords[representative, 1L] |
              coords[, 2L] != location_coords[representative, 2L])) {
        stop("Each location_id must map to one coordinate pair.")
      }
    }

    if (!external_focal) {
      focal_location <- location_id[focal_index]
      focal_location_pos <- match(focal_location, unique_locations)
      focal_xy <- location_coords[focal_location_pos, , drop = FALSE]
    }

    dx <- location_coords[, 1] - focal_xy[1, 1]
    dy <- location_coords[, 2] - focal_xy[1, 2]
    location_distances <- sqrt(dx^2 + dy^2)

    if (adaptive) {
      k <- as.integer(min(bandwidth, length(unique_locations)))
      ord <- order(location_distances)
      neighbor_location_pos <- ord[seq_len(k)]
      local_bandwidth <- max(location_distances[neighbor_location_pos])
      if (!is.null(max_distance)) {
        unconstrained_bandwidth <- local_bandwidth
        neighbor_location_pos <- neighbor_location_pos[
          location_distances[neighbor_location_pos] <= max_distance]
        local_bandwidth <- min(local_bandwidth, max_distance)
      }
      neighbor_locations <- unique_locations[neighbor_location_pos]
    } else {
      neighbor_location_pos <- which(location_distances <= bandwidth)
      neighbor_locations <- unique_locations[neighbor_location_pos]
      local_bandwidth <- bandwidth
    }

    neighbor_index <- which(location_id %in% neighbor_locations)

    # Expand location-level distances back to row-level distances
    distance_lookup <- stats::setNames(
      location_distances[neighbor_location_pos],
      neighbor_locations
    )

    row_distances <- unname(distance_lookup[location_id[neighbor_index]])

    out <- list(
      neighbor_index = neighbor_index,
      distances = row_distances,
      local_bandwidth = local_bandwidth,
      all_distances = location_distances,
      neighbor_unit = neighbor_unit,
      neighbor_location_id = neighbor_locations
    )
    if (!is.null(max_distance)) {
      out$unconstrained_bandwidth <- unconstrained_bandwidth
      out$bandwidth_capped <- unconstrained_bandwidth > max_distance
    }
    return(out)
  }
}

# Validate opt-in controls without changing the legacy argument path.
gwrf_check_constraints <- function(max_distance, min_neighbors, adaptive, bandwidth) {
  if (is.null(max_distance) && is.null(min_neighbors)) return(invisible(TRUE))
  if (!is.logical(adaptive) || length(adaptive) != 1L || is.na(adaptive)) {
    stop("adaptive must be TRUE or FALSE.")
  }
  if (!is.numeric(bandwidth) || length(bandwidth) != 1L ||
      !is.finite(bandwidth) || bandwidth <= 0 ||
      (adaptive && bandwidth %% 1 != 0)) {
    stop("bandwidth must be finite and positive (integer if adaptive).")
  }
  if (!is.null(max_distance)) {
    if (!adaptive) stop("max_distance requires adaptive = TRUE.")
    if (!is.numeric(max_distance) || length(max_distance) != 1L ||
        !is.finite(max_distance) || max_distance <= 0) {
      stop("max_distance must be one positive finite number.")
    }
  }
  if (!is.null(min_neighbors)) {
    if (!is.numeric(min_neighbors) || length(min_neighbors) != 1L ||
        !is.finite(min_neighbors) || min_neighbors < 1 || min_neighbors %% 1 != 0) {
      stop("min_neighbors must be a positive integer.")
    }
    if (adaptive && min_neighbors > bandwidth) {
      stop("min_neighbors cannot exceed adaptive bandwidth.")
    }
  }
  invisible(TRUE)
}
