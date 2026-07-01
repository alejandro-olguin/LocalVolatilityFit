# Issue 4 — duplicated internal helper `.bs_call` (maintainability risk).
#
# `.bs_call` is defined twice: R/dupire.R uses the signature
# (s, k, tau, r_d, r_f, sigma) and R/lv_methods.R uses (s, k, t, r_d, q, sigma).
# Only one survives in the package namespace (whichever file R collates last),
# and every caller silently depends on that winner. The two implementations are
# numerically equivalent *today*, so this is not a live pricing bug — but the
# divergent signatures make it fragile: an edit to one copy, or a collation
# order change, could alter results with no compile-time warning.
#
# This guard pins the surviving `.bs_call` to an independent Black-Scholes
# reference so any future divergence between the copies is caught immediately.
# The lasting fix is to keep a single shared definition.

test_that("the internal .bs_call matches a reference Black-Scholes price", {
  bs_call <- get(".bs_call", envir = asNamespace("LocalVolatilityFit"))

  ref_bs_call <- function(s, k, tau, r_d, r_f, sigma) {
    d1 <- (log(s / k) + (r_d - r_f + 0.5 * sigma^2) * tau) / (sigma * sqrt(tau))
    d2 <- d1 - sigma * sqrt(tau)
    s * exp(-r_f * tau) * pnorm(d1) - k * exp(-r_d * tau) * pnorm(d2)
  }

  s <- 100; k <- c(80, 100, 120); tau <- 0.5
  r_d <- 0.03; r_f <- 0.01; sigma <- c(0.20, 0.25, 0.30)

  expect_equal(bs_call(s, k, tau, r_d, r_f, sigma),
               ref_bs_call(s, k, tau, r_d, r_f, sigma),
               tolerance = 1e-10)
})
