test_that("external focal coordinates select only candidate rows", {
  coords <- cbind(c(0, 2, 5, 8), 0)
  nb <- build_neighbors(coords, bandwidth = 2, focal_coords = c(3, 0))
  expect_equal(nb$neighbor_index, c(2L, 3L))
  expect_equal(nb$distances, c(1, 2))
  expect_equal(nb$local_bandwidth, 2)
  expect_equal(nb$all_distances, c(3, 1, 2, 5))
})

test_that("external fixed neighborhoods can be empty", {
  coords <- cbind(c(0, 2, 5, 8), 0)
  nb <- build_neighbors(coords, bandwidth = 0.5, adaptive = FALSE,
                        focal_coords = c(3, 0))
  expect_length(nb$neighbor_index, 0)
  expect_length(nb$distances, 0)
  expect_equal(nb$local_bandwidth, 0.5)
})

test_that("external location neighborhoods retain repeated rows", {
  coords <- cbind(rep(c(0, 2, 5), each = 2), 0)
  ids <- rep(c("A", "B", "C"), each = 2)
  nb <- build_neighbors(coords, bandwidth = 2,
                        focal_coords = c(3, 0),
                        neighbor_unit = "location", location_id = ids)
  expect_equal(nb$neighbor_location_id, c("B", "C"))
  expect_equal(nb$neighbor_index, 3:6)
  expect_equal(nb$distances, c(1, 1, 2, 2))
  expect_equal(nb$local_bandwidth, 2)
})

test_that("external and indexed focal coordinates agree at the same location", {
  coords <- cbind(rep(c(0, 2, 5), each = 2), 0)
  ids <- rep(c("A", "B", "C"), each = 2)
  for (unit in c("row", "location")) {
    for (adaptive in c(TRUE, FALSE)) {
      expect_equal(
        build_neighbors(coords, focal_index = 3L, bandwidth = 2,
                        adaptive = adaptive, neighbor_unit = unit,
                        location_id = ids),
        build_neighbors(coords, bandwidth = 2, adaptive = adaptive,
                        neighbor_unit = unit, location_id = ids,
                        focal_coords = c(2, 0))
      )
    }
  }
})

test_that("external focal coordinates require unambiguous valid inputs", {
  coords <- cbind(1:5, 0)
  expect_error(build_neighbors(coords, 1, 3, focal_coords = c(1, 0)),
               "not both")
  expect_error(build_neighbors(coords, bandwidth = 3), "focal_index")
  expect_error(build_neighbors(coords, bandwidth = 3, focal_coords = c(1, NA)),
               "finite numeric")
  expect_error(build_neighbors(coords, bandwidth = 3, focal_coords = 1),
               "finite numeric")
  expect_error(build_neighbors(coords[FALSE, , drop = FALSE], bandwidth = 3,
                               focal_coords = c(1, 0)), "nonempty")
  expect_error(build_neighbors(coords, bandwidth = 1.5,
                               focal_coords = c(1, 0)), "positive integer")
})
