#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @useDynLib LocalVolatilityFit, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom LocalVolatility batch_price_american_lv batch_price_european_lv
#' @importFrom stats aggregate approx approxfun coef lm median optim plogis
#'   pnorm predict qlogis quantile residuals
#' @importFrom utils globalVariables
## usethis namespace: end
NULL

# Silence R CMD check notes for tidy-data column names referenced via
# non-standard evaluation inside dplyr verbs and within() blocks.
globalVariables(c(
  "spot", "k", "tau", "r_d", "r_f", "fwd", "m", "sqrt_tau",
  "w_obs", "implied_volatility"
))

# Tidy-data quote schema --------------------------------------------------

#' Tidy option-quote data for local-volatility calibration
#'
#' Every calibration and reconstruction entry point in \pkg{LocalVolatilityFit}
#' consumes a single *tidy* data frame of option quotes, following Wickham's
#' tidy-data standard: each row is one observation (a single option quote) and
#' each column is one variable. No column encodes more than one variable, and
#' no variable is spread across multiple columns.
#'
#' @section Columns:
#' The full vocabulary of recognised variables is below. Individual routes use
#' the subset they need (see each function's own `@param data`); supplying extra
#' columns is harmless.
#' \describe{
#'   \item{`spot`}{Underlying spot price \eqn{S} (numeric, > 0).}
#'   \item{`k`}{Strike price \eqn{K} (numeric, > 0).}
#'   \item{`tau`}{Time to expiry in years \eqn{\tau} (numeric, > 0).}
#'   \item{`r_d`}{Domestic / discount risk-free rate (numeric, continuously
#'     compounded).}
#'   \item{`r_f`}{Foreign rate or continuous dividend / cost-of-carry yield
#'     (numeric). Named `q` in the American price-space routes, where it plays
#'     the same cost-of-carry role.}
#'   \item{`type`}{Option type, `"call"` or `"put"` (character).}
#'   \item{`implied_volatility`}{Black-Scholes implied volatility (numeric,
#'     > 0). Required by the implied-vol / Dupire routes.}
#'   \item{`price`}{Observed option price (numeric, > 0). Required by the
#'     price-space routes (American calibration, Andreasen-Huge).}
#'   \item{`w`}{Non-negative observation weight used in the calibration loss
#'     (numeric, >= 0). Rows with `w == 0` are skipped.}
#' }
#'
#' @section Tidy-data expectations:
#' \itemize{
#'   \item One option quote per row; never aggregate multiple quotes into a
#'     single cell.
#'   \item One variable per column; keep `k`, `tau`, and rates in separate
#'     columns rather than encoding them in a composite key.
#'   \item Maturities need not be regularly spaced, and strikes need not be
#'     shared across maturities. Routes that fit per-maturity slices simply
#'     `split()` on the `tau` column.
#' }
#'
#' @name lvfit-data
#' @keywords internal
NULL
