# Issue 2 — no maturity survives the >= 3-strike filter.
#
# fit_parabolic_iv_slices() drops maturities with fewer than 3 observations and
# then does do.call(rbind, rows). When every maturity is dropped, `rows` is
# empty and the function returns NULL. The caller's guard
#   if (nrow(params) < 2L) stop(...)
# then evaluates nrow(NULL) -> NULL and stop() never sees a usable condition,
# so the user gets the cryptic base error "argument is of length zero" instead
# of the intended, actionable message.

test_that("fit_parabolic_iv_slices returns an empty tibble, not NULL", {
  d <- data.frame(
    spot = 100, k = c(90, 110, 95, 105),
    tau = c(0.1, 0.1, 0.2, 0.2), r_d = 0.02, r_f = 0,
    implied_volatility = c(0.2, 0.2, 0.19, 0.21)
  )
  params <- fit_parabolic_iv_slices(d)

  expect_false(is.null(params))          # currently FAILS: returns NULL
  expect_equal(nrow(params), 0L)
})

test_that("reconstruct_european_lv_dupire gives a clear error, not 'length zero'", {
  d <- data.frame(
    spot = 100, k = c(90, 110, 95, 105),
    tau = c(0.1, 0.1, 0.2, 0.2), r_d = 0.02, r_f = 0,
    implied_volatility = c(0.2, 0.2, 0.19, 0.21)
  )
  # Should surface the intended "need >= 2 maturities" guidance, and must NOT
  # leak the base R "argument is of length zero" error.
  expect_error(
    reconstruct_european_lv_dupire(d, u_min = 50, u_max = 200,
                                   t_min = 0, t_max = 0.2, n_u = 10, n_t = 10),
    regexp = "maturit",
    ignore.case = TRUE
  )
})
