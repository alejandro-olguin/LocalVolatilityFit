# Issue 1 — knot-dimension mismatch for small calibration sets.
#
# The bug was an internal inconsistency between the package's own helpers:
# get_knot_points_xy() used floor(n_obs / n_maturities) for the knot *count*
# while get_knots_xy() built the u-axis with max(2L, u_points). When
# floor(n_obs / n_maturities) <= 1 the two disagreed: the reshaped knot matrix
# had nrow = 1 but the u-axis had length 2, and akima::bicubic aborted with
#   "dim(z)[1] and length of x differs!".
#
# The fix floors the spatial knot count at 2 everywhere, so the helpers stay
# mutually consistent and interpolation succeeds regardless of data size.

test_that("get_knot_points_xy floors the spatial knot count at 2", {
  # 3 observations spread across 3 maturities => floor(3 / 3) == 1 pre-fix.
  kp <- get_knot_points_xy(n_obs = 3, tau = c(0.1, 0.2, 0.3))
  expect_gte(kp$u_points, 2L)
})

test_that("helper-built knot count and u-axis length agree for small data", {
  n_obs <- 3L
  tau   <- c(0.1, 0.2, 0.3)

  kp <- get_knot_points_xy(n_obs, tau)
  kx <- get_knots_xy(n_obs, tau, u_min = 50, u_max = 150)

  # The reshaped knot matrix has nrow = u_points; akima needs it to equal the
  # length of the u-axis.
  expect_equal(kp$u_points, length(kx$u))
})

test_that("get_sigma_interpolated works for a small dataset via the real helpers", {
  n_obs <- 3L
  tau   <- c(0.1, 0.2, 0.3)

  knot_points_xy <- get_knot_points_xy(n_obs, tau)
  knots_xy       <- get_knots_xy(n_obs, tau, u_min = 50, u_max = 150)
  grid_xy        <- get_grid_xy(50, 150, 0, 0.3, 10, 10)
  sigma_init     <- rep(0.2, knot_points_xy$u_points * knot_points_xy$t_points)

  sigma <- get_sigma_interpolated(sigma_init, knot_points_xy, knots_xy, grid_xy)

  expect_true(is.matrix(sigma))
  expect_true(all(is.finite(sigma)))
  expect_equal(dim(sigma), c(11L, 11L))
})
