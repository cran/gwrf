test_that("parallel focal fitting matches serial fitting", {

  skip_on_os("windows")

  set.seed(42)

  n_locations <- 20L
  n_reps <- 5L
  n <- n_locations * n_reps

  location_id <- rep(
    sprintf("loc_%02d", seq_len(n_locations)),
    each = n_reps
  )

  coords <- cbind(
    x = rep(seq_len(n_locations), each = n_reps),
    y = rep(0, n)
  )

  x1 <- rnorm(n)
  x2 <- runif(n)

  dat <- data.frame(
    y = 2 * x1 - x2 + rnorm(n, sd = 0.25),
    x1 = x1,
    x2 = x2,
    location_id = location_id
  )

  focal_indices <- as.integer(
    seq(1L, nrow(dat), by = n_reps)
  )

  serial_fit <- fit_gwrf(
    y ~ x1 + x2,
    data = dat,
    coords = coords,
    bandwidth = 5,
    adaptive = TRUE,
    neighbor_unit = "location",
    location_id = "location_id",
    num.trees = 50,
    focal_indices = focal_indices,
    seed = 123,
    verbose = FALSE,
    n_workers = 1L,
    num.threads = 1L
  )

  parallel_fit <- fit_gwrf(
    y ~ x1 + x2,
    data = dat,
    coords = coords,
    bandwidth = 5,
    adaptive = TRUE,
    neighbor_unit = "location",
    location_id = "location_id",
    num.trees = 50,
    focal_indices = focal_indices,
    seed = 123,
    verbose = FALSE,
    n_workers = 2L,
    num.threads = 1L
  )

  expect_equal(
    serial_fit$local_results,
    parallel_fit$local_results,
    tolerance = 1e-12
  )

  expect_equal(
    serial_fit$diagnostics,
    parallel_fit$diagnostics,
    tolerance = 1e-12
  )
})
