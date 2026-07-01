# Dupire-based local volatility calibration for European markets.
#
# The price-based calibration in reconstruct_european_local_volatility() is
# non-identifiable: many different σ(K,T) surfaces reproduce the same set of
# European prices. The routines here offer the principled alternative:
#
#   1) fit a smooth implied-vol surface in total-variance space,
#   2) derive σ_loc analytically via the Dupire equation,
#
# which gives a *unique* LV surface consistent with the observed vol surface.
# For typical FX / equity-index smiles a per-maturity quadratic in
# log-moneyness (total variance w(m) ≈ a + b m + c m²) is a stable, robust
# parametrisation — closed-form OLS, no optimiser, always converges, and
# matches market IVs to a few basis points for shallow-smile instruments.


#' Fit parabolic (quadratic-in-log-moneyness) total-variance slices
#'
#' Fits one \eqn{w(m) = a + b\,m + c\,m^2} slice per unique maturity in
#' \code{data}, where total variance \eqn{w = \sigma_{IV}^2 \tau} and
#' \eqn{m = \ln(K/F)} with forward \eqn{F = S\exp((r_d - r_f)\tau)}. Each
#' slice is a linear regression in closed form — no numerical optimisation,
#' no initial guess sensitivity.
#'
#' @param data Tibble with columns \code{spot, k, tau, r_d, r_f,
#'   implied_volatility}. Maturities with fewer than 3 observations are
#'   dropped silently.
#' @return Tibble with one row per fitted maturity and columns
#'   \code{tau, a, b, c, rss, n_obs}.
#' @export
fit_parabolic_iv_slices <- function(data) {
  df <- data |>
    dplyr::mutate(
      fwd = spot * exp((r_d - r_f) * tau),
      m   = log(k / fwd)
    )
  slices <- split(df, df$tau)
  slices <- slices[vapply(slices, nrow, integer(1)) >= 3L]
  rows <- lapply(slices, function(slice) {
    tau_  <- unique(slice$tau)[1L]
    w_obs <- slice$implied_volatility^2 * tau_
    mod   <- stats::lm(w_obs ~ slice$m + I(slice$m^2))
    co    <- as.numeric(stats::coef(mod))
    tibble::tibble(tau = tau_, a = co[1], b = co[2], c = co[3],
                   rss = sum(stats::residuals(mod)^2),
                   n_obs = nrow(slice))
  })
  if (length(rows) == 0L) {
    return(tibble::tibble(tau = numeric(0), a = numeric(0), b = numeric(0),
                          c = numeric(0), rss = numeric(0),
                          n_obs = integer(0)))
  }
  do.call(rbind, rows)
}

#' Evaluate a parabolic-slice total-variance / IV surface
#'
#' @param params Tibble from \code{\link{fit_parabolic_iv_slices}}.
#' @param m Numeric vector of log-moneyness query points.
#' @param tau Numeric vector of maturities (same length as \code{m}, OR a
#'   scalar when \code{m} is a vector for a single slice).
#' @return List with numeric vectors \code{w} (total variance) and
#'   \code{iv} (implied vol). Length matches the longer of \code{m}, \code{tau}.
#' @export
eval_parabolic_iv <- function(params, m, tau) {
  n <- max(length(m), length(tau))
  if (length(m)   == 1L) m   <- rep(m,   n)
  if (length(tau) == 1L) tau <- rep(tau, n)
  a  <- stats::approx(params$tau, params$a, xout = tau, rule = 2)$y
  b  <- stats::approx(params$tau, params$b, xout = tau, rule = 2)$y
  cc <- stats::approx(params$tau, params$c, xout = tau, rule = 2)$y
  w  <- pmax(a + b * m + cc * m^2, 1e-10)
  iv <- sqrt(w / pmax(tau, 1e-10))
  list(w = w, iv = iv)
}

# Black-Scholes call price — used internally to build a dense call-price
# matrix that Dupire can invert.
#' Black-Scholes call price (internal)
#'
#' Vectorised European call price under Black-Scholes with a cost-of-carry
#' rate. Shared across the Dupire-based routes to build the dense call-price
#' matrix that `.dupire_inversion()` differentiates.
#'
#' @param s Spot price (numeric, recyclable).
#' @param k Strike (numeric).
#' @param tau Time to expiry in years (numeric).
#' @param r_d Domestic / discount rate (numeric).
#' @param r_f Foreign rate or dividend yield / cost of carry (numeric).
#' @param sigma Volatility (numeric); floored internally to avoid a zero
#'   denominator.
#' @return Numeric vector of call prices.
#' @noRd
.bs_call <- function(s, k, tau, r_d, r_f, sigma) {
  sqrtT <- sqrt(tau)
  sigS  <- pmax(sigma * sqrtT, 1e-12)
  d1 <- (log(s / k) + (r_d - r_f + 0.5 * sigma^2) * tau) / sigS
  d2 <- d1 - sigS
  s * exp(-r_f * tau) * stats::pnorm(d1) - k * exp(-r_d * tau) * stats::pnorm(d2)
}

# Dupire inversion on a regular (K, tau) grid.
# Forward-diff in tau, central-diff in K, clamp negatives/NA to nearest valid.
#' Dupire inversion on a regular (K, tau) grid (internal)
#'
#' Recovers local variance from a dense call-price matrix via a finite-difference
#' discretisation of Dupire's equation: forward difference in `tau`, central
#' difference in `K` (one-sided at the boundaries). Non-finite or negative local
#' variances are set to `NA` for the caller to backfill.
#'
#' @param call_mat Numeric `length(K_grid)` x `length(tau_grid)` matrix of call
#'   prices.
#' @param K_grid Uniformly spaced strike grid (numeric).
#' @param tau_grid Maturity grid (numeric).
#' @param r_d_vec,r_f_vec Per-maturity domestic and foreign rates (numeric,
#'   length `length(tau_grid)`).
#' @return Numeric local-volatility matrix (`sqrt` of local variance), with `NA`
#'   where the inversion was invalid.
#' @noRd
.dupire_inversion <- function(call_mat, K_grid, tau_grid, r_d_vec, r_f_vec) {
  nK <- length(K_grid); nT <- length(tau_grid)

  dCdT <- matrix(NA_real_, nK, nT)
  dTau <- diff(tau_grid)
  dCdT[, 1:(nT - 1L)] <- (call_mat[, 2:nT] - call_mat[, 1:(nT - 1L)]) /
                        matrix(rep(dTau, each = nK), nK, nT - 1L)
  dCdT[, nT] <- dCdT[, nT - 1L]

  dK <- K_grid[2L] - K_grid[1L]  # K_grid is uniform by construction
  dCdK <- matrix(NA_real_, nK, nT)
  dCdK[2:(nK - 1L), ] <- (call_mat[3:nK, ] - call_mat[1:(nK - 2L), ]) / (2 * dK)
  dCdK[1L, ]  <- (call_mat[2L, ]  - call_mat[1L, ])  / dK
  dCdK[nK, ]  <- (call_mat[nK, ]  - call_mat[nK - 1L, ]) / dK

  d2CdK2 <- matrix(NA_real_, nK, nT)
  d2CdK2[2:(nK - 1L), ] <- (call_mat[3:nK, ] - 2 * call_mat[2:(nK - 1L), ] +
                            call_mat[1:(nK - 2L), ]) / dK^2
  d2CdK2[1L, ]  <- d2CdK2[2L, ]
  d2CdK2[nK, ]  <- d2CdK2[nK - 1L, ]

  K_mat   <- matrix(rep(K_grid,      nT), nK, nT)
  r_d_mat <- matrix(rep(r_d_vec, each = nK), nK, nT)
  r_f_mat <- matrix(rep(r_f_vec, each = nK), nK, nT)
  numer   <- dCdT + (r_d_mat - r_f_mat) * K_mat * dCdK + r_f_mat * call_mat
  denom   <- 0.5 * K_mat^2 * d2CdK2
  lv_sq   <- numer / denom
  lv_sq[!is.finite(lv_sq) | lv_sq < 0] <- NA_real_
  sqrt(lv_sq)
}

#' Reconstruct a European local-volatility surface via SVI-adjacent Dupire
#'
#' Principled alternative to \code{\link{reconstruct_european_local_volatility}}:
#' fit a smooth implied-vol surface with a per-maturity quadratic in log
#' moneyness, then invert Dupire's equation to recover
#' \eqn{\sigma_{\text{loc}}(K, T)}. Unlike price-based optimisation, this
#' gives a *unique* LV surface consistent with the fitted IV surface — no
#' local minima, no zebra-stripe pathology.
#'
#' @param data Quote tibble — requires columns \code{spot, k, tau, r_d, r_f,
#'   implied_volatility}.
#' @param u_min,u_max Target PDE domain bounds. The returned \code{sigma}
#'   matrix spans this range; outside the Dupire working domain the LV is
#'   flat-extrapolated to the nearest boundary value.
#' @param t_min,t_max Target time domain. \code{t_min = 0} is typical.
#' @param n_u,n_t Number of spatial / time intervals; the output matrix has
#'   dimensions \code{(n_u + 1) x (n_t + 1)}.
#' @param k_fit_lo,k_fit_hi Internal Dupire strike grid bounds. Defaults to
#'   \code{0.5 * spot} and \code{2 * spot} — wide enough to avoid edge
#'   artefacts, narrow enough that the BS reconstruction is accurate.
#' @param n_k_fit,n_tau_fit Resolution of the internal Dupire grid.
#' @param sigma_floor,sigma_cap Clamp on the output LV.
#'
#' @return List with:
#' \itemize{
#'   \item \code{sigma} — \code{(n_u + 1) x (n_t + 1)} LV matrix on the
#'     requested PDE grid.
#'   \item \code{iv_rmse} — in-sample IV RMSE of the parabolic fit.
#'   \item \code{params} — parabolic slice parameters.
#'   \item \code{K_grid}, \code{tau_grid}, \code{lv_mat} — internal Dupire
#'     grid and LV matrix (useful for custom interpolation).
#' }
#'
#' @export
reconstruct_european_lv_dupire <- function(data,
                                           u_min, u_max,
                                           t_min, t_max,
                                           n_u, n_t,
                                           k_fit_lo = NULL,
                                           k_fit_hi = NULL,
                                           n_k_fit  = 121L,
                                           n_tau_fit = 80L,
                                           sigma_floor = 1e-4,
                                           sigma_cap   = 1.0) {
  # 1. Per-maturity parabolic IV fit
  params <- fit_parabolic_iv_slices(data)
  if (nrow(params) < 2L)
    stop("Need quotes at >= 2 maturities with >= 3 strikes each.")

  # In-sample IV RMSE diagnostic
  df_prep <- data |>
    dplyr::mutate(fwd = spot * exp((r_d - r_f) * tau),
                  m = log(k / fwd))
  iv_fit <- eval_parabolic_iv(params, df_prep$m, df_prep$tau)$iv
  iv_rmse <- sqrt(mean((iv_fit - df_prep$implied_volatility)^2))

  # 2. Average rates per tau (nearly constant across strikes at fixed tau)
  rates <- data |>
    dplyr::group_by(tau) |>
    dplyr::summarise(r_d = mean(r_d), r_f = mean(r_f), .groups = "drop") |>
    dplyr::arrange(tau)

  spot <- data$spot[1L]
  if (is.null(k_fit_lo)) k_fit_lo <- 0.5 * spot
  if (is.null(k_fit_hi)) k_fit_hi <- 2.0 * spot

  K_grid   <- seq(k_fit_lo, k_fit_hi, length.out = n_k_fit)
  tau_grid <- seq(min(params$tau), max(params$tau), length.out = n_tau_fit)

  r_d_vec <- stats::approx(rates$tau, rates$r_d, tau_grid, rule = 2)$y
  r_f_vec <- stats::approx(rates$tau, rates$r_f, tau_grid, rule = 2)$y

  # 3. Dense call price matrix via parabolic IV
  call_mat <- matrix(NA_real_, nrow = n_k_fit, ncol = n_tau_fit)
  for (j in seq_along(tau_grid)) {
    tau_j <- tau_grid[j]
    r_d_j <- r_d_vec[j]; r_f_j <- r_f_vec[j]
    fwd_j <- spot * exp((r_d_j - r_f_j) * tau_j)
    m_j   <- log(K_grid / fwd_j)
    iv_j  <- eval_parabolic_iv(params, m_j, tau_j)$iv
    call_mat[, j] <- .bs_call(spot, K_grid, tau_j, r_d_j, r_f_j, iv_j)
  }

  # 4. Dupire inversion
  lv_mat <- .dupire_inversion(call_mat, K_grid, tau_grid, r_d_vec, r_f_vec)

  # Fill NaN/NA cells: tau-direction linear interp (needs >= 2 valid points),
  # then the ATM-IV fallback below covers rows that were entirely NA.
  for (i in seq_len(nrow(lv_mat))) {
    vals <- lv_mat[i, ]
    idx  <- which(!is.na(vals))
    if (length(idx) >= 2L && length(idx) < length(vals)) {
      lv_mat[i, ] <- stats::approx(tau_grid[idx], vals[idx], tau_grid,
                                   rule = 2)$y
    }
  }
  # Any remaining NAs (whole row empty) — fall back to spot ATM IV at that tau
  if (any(is.na(lv_mat))) {
    for (j in seq_len(ncol(lv_mat))) {
      if (any(is.na(lv_mat[, j]))) {
        fwd_j <- spot * exp((r_d_vec[j] - r_f_vec[j]) * tau_grid[j])
        atm_iv <- eval_parabolic_iv(params, log(spot / fwd_j), tau_grid[j])$iv
        lv_mat[is.na(lv_mat[, j]), j] <- atm_iv
      }
    }
  }
  lv_mat <- pmin(pmax(lv_mat, sigma_floor), sigma_cap)

  # 5. Interpolate onto the requested PDE grid with flat extrapolation
  u_pde <- seq(u_min, u_max, length.out = n_u + 1L)
  t_pde <- seq(t_min, t_max, length.out = n_t + 1L)
  u_q <- pmin(pmax(u_pde, K_grid[1L]), K_grid[length(K_grid)])
  t_q <- pmin(pmax(t_pde, tau_grid[1L]), tau_grid[length(tau_grid)])
  sigma_pde <- matrix(NA_real_, nrow = length(u_pde), ncol = length(t_pde))
  # bilinear via two 1D passes
  for (j in seq_along(t_q)) {
    row_at_t <- apply(lv_mat, 1L, function(row) {
      stats::approx(tau_grid, row, t_q[j], rule = 2)$y
    })
    sigma_pde[, j] <- stats::approx(K_grid, row_at_t, u_q, rule = 2)$y
  }
  sigma_pde <- pmin(pmax(sigma_pde, sigma_floor), sigma_cap)

  list(
    sigma    = sigma_pde,
    iv_rmse  = iv_rmse,
    params   = params,
    K_grid   = K_grid,
    tau_grid = tau_grid,
    lv_mat   = lv_mat
  )
}
