# Issue 3 — Andreasen-Huge route silently ignores a missing `price` column.
#
# reconstruct_european_lv_andreasen_huge() calibrates each slice against
# sum((model_price - sl$price)^2). Every other European route documents an
# implied_volatility-based schema, and the package README lists these methods
# as interchangeable "behind a common API". When a caller passes IV-only data
# (no `price` column), `sl$price` is NULL, so the residual vector is length 0,
# the per-slice loss is identically 0, and L-BFGS-B is a no-op: the function
# returns the flat initial guess (median IV per slice) while reporting success.
#
# That silent, data-independent result is worse than an error. The routine
# should either (a) require and validate `price`, erroring clearly when it is
# absent, or (b) derive prices from implied_volatility like the sibling routes.

test_that("Andreasen-Huge does not silently produce a data-independent fit", {
  quotes <- make_euro_quotes()             # pronounced smile, includes `price`
  quotes_iv_only <- quotes[, setdiff(names(quotes), "price")]

  # A correct implementation should either (a) error clearly that `price` is
  # required, or (b) actually calibrate to the smile. The current code does
  # neither: `sl$price` is NULL, the per-slice loss is identically 0, and the
  # optimiser never leaves the flat median-IV initial guess -- so the smile is
  # ignored and the in-sample IV fit is an order of magnitude worse than a
  # genuine calibration on the same quotes.
  res <- tryCatch(
    suppressWarnings(reconstruct_european_lv_andreasen_huge(
      quotes_iv_only, u_min = 50, u_max = 200,
      t_min = 0, t_max = 1.0, n_u = 20, n_t = 20
    )),
    error = function(e) e
  )

  if (inherits(res, "error")) {
    expect_match(conditionMessage(res), "price", ignore.case = TRUE)
  } else {
    # The same quotes fit with `price` present reach iv_rmse ~ 0.003; the
    # buggy no-op fit lands near ~0.03 (comparable to the smile's own spread).
    expect_lt(res$iv_rmse, 0.01)          # currently FAILS: flat / no-op fit
  }
})
