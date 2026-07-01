# Alternative local-volatility calibration routes for European markets.
#
# These all share the same output: a dense local-volatility matrix (K × τ)
# suitable for feeding into the 2D ADR pricer. They differ in HOW they map
# observed option IVs into a smooth implied-vol surface before applying
# Dupire's equation.
#
#   route                       ref
#   --------------------------  ----------------------------------------------
#   parabolic-in-m per slice    (existing reconstruct_european_lv_dupire)
#   SSVI surface                Gatheral & Jacquier 2014
#   2D spline in total variance mgcv GAM tensor product
#   Andreasen-Huge              Andreasen & Huge 2011 (Risk magazine)
#
# All routes return a list with the same schema:
#   $lv_mat      (n_K × n_tau) numeric matrix
#   $K_grid      numeric vector, length n_K
#   $tau_grid    numeric vector, length n_tau
#   $iv_rmse     scalar, in-sample IV RMSE
#   $method      character label
#   $params      method-specific parameters (for diagnostics)


# -- Shared helpers ---------------------------------------------------------

# `.bs_call` is defined once in dupire.R (signature s, k, tau, r_d, r_f, sigma)
# and shared across both files; all calls here are positional and compatible.

# Dupire inversion on a call price matrix (K × tau) given per-tau rates.
#' Dupire inversion with NA backfill (internal)
#'
#' Variant of the Dupire finite-difference inversion shared by the SSVI,
#' spline, and Andreasen-Huge routes. In addition to the core inversion it
#' backfills `NA` cells by flat extrapolation across `tau` per strike, replaces
#' any residual `NA` with the matrix median, and clamps the result into
#' `[1e-4, 1.0]`.
#'
#' @param call_mat Numeric `length(K)` x `length(tau_vec)` matrix of call prices.
#' @param K Uniformly spaced strike grid (numeric).
#' @param tau_vec Maturity grid (numeric).
#' @param r_d_vec,r_f_vec Per-maturity domestic and foreign rates (numeric,
#'   length `length(tau_vec)`).
#' @return Numeric local-volatility matrix, finite and clamped.
#' @noRd
.dupire_from_calls <- function(call_mat, K, tau_vec, r_d_vec, r_f_vec) {
  nK <- length(K); nT <- length(tau_vec)
  dCdT <- matrix(NA_real_, nK, nT)
  dCdT[, 1:(nT-1)] <- (call_mat[, 2:nT] - call_mat[, 1:(nT-1)]) /
                     matrix(rep(diff(tau_vec), each = nK), nK, nT-1)
  dCdT[, nT] <- dCdT[, nT-1]
  dCdK <- matrix(NA_real_, nK, nT)
  d2CdK2 <- matrix(NA_real_, nK, nT)
  dK <- K[2] - K[1]
  for (j in seq_len(nT)) {
    dCdK[2:(nK-1), j] <- (call_mat[3:nK, j] - call_mat[1:(nK-2), j]) / (2*dK)
    dCdK[1, j]  <- (call_mat[2, j] - call_mat[1, j]) / dK
    dCdK[nK, j] <- (call_mat[nK, j] - call_mat[nK-1, j]) / dK
    d2CdK2[2:(nK-1), j] <- (call_mat[3:nK, j] - 2*call_mat[2:(nK-1), j] +
                            call_mat[1:(nK-2), j]) / dK^2
    d2CdK2[1, j]  <- d2CdK2[2, j]
    d2CdK2[nK, j] <- d2CdK2[nK-1, j]
  }
  K_mat   <- matrix(rep(K, nT), nK, nT)
  r_d_mat <- matrix(rep(r_d_vec, each = nK), nK, nT)
  r_f_mat <- matrix(rep(r_f_vec, each = nK), nK, nT)
  numer <- dCdT + (r_d_mat - r_f_mat) * K_mat * dCdK + r_f_mat * call_mat
  denom <- 0.5 * K_mat^2 * d2CdK2
  lv2 <- numer / denom
  lv2[!is.finite(lv2) | lv2 < 0] <- NA_real_
  # Backfill NAs column-wise (flat extrapolation across tau per strike)
  for (i in seq_len(nrow(lv2))) {
    if (any(is.na(lv2[i, ]))) {
      idx <- which(!is.na(lv2[i, ]))
      if (length(idx) > 0)
        lv2[i, ] <- approx(tau_vec[idx], lv2[i, idx], tau_vec, rule = 2)$y
    }
  }
  lv2[is.na(lv2)] <- median(lv2, na.rm = TRUE)
  pmin(pmax(sqrt(lv2), 1e-4), 1.0)
}


#' Reconstruct a European LV surface via SSVI + Dupire
#'
#' Fits the Gatheral-Jacquier (2014) Surface SVI model to the whole vol
#' surface with three global parameters (rho, eta, gamma). The ATM total
#' variance theta(tau) is interpolated from the market's ATM IVs. Dupire
#' inversion then yields a unique local volatility surface consistent with
#' the fitted IV surface and free of static arbitrage when the Gatheral
#' conditions eta*(1+|rho|) <= 2 hold.
#'
#' @param data Data frame of FX/European option quotes with columns
#'   \code{spot, k, tau, r_d, r_f, implied_volatility}.
#' @param u_min,u_max,t_min,t_max,n_u,n_t Pricing-grid geometry (same
#'   semantics as \code{\link{reconstruct_european_lv_dupire}}).
#' @param K_grid_n Number of K nodes for the internal Dupire grid.
#' @param tau_grid_n Number of tau nodes for the internal Dupire grid.
#' @return List with \code{lv_mat}, \code{K_grid}, \code{tau_grid},
#'   \code{iv_rmse}, \code{method}, \code{params}.
#' @export
reconstruct_european_lv_ssvi <- function(data, u_min, u_max, t_min, t_max,
                                         n_u, n_t,
                                         K_grid_n  = 101,
                                         tau_grid_n = 80) {
  spot_val <- median(data$spot)
  # Log-moneyness
  dfp <- within(data, {
    fwd <- spot * exp((r_d - r_f) * tau)
    m   <- log(k / fwd)
  })
  tau_unique <- sort(unique(dfp$tau))

  # theta(tau): ATM total variance — from the observation closest to m=0 per tau
  atm_w <- sapply(tau_unique, function(t) {
    sl <- dfp[dfp$tau == t, ]
    i  <- which.min(abs(sl$m))
    sl$implied_volatility[i]^2 * t
  })
  theta_fun <- approxfun(tau_unique, atm_w, rule = 2)

  # SSVI formula
  ssvi_w <- function(m, theta, rho, eta, gamma) {
    phi <- eta * theta^(-gamma)
    x   <- phi * m + rho
    0.5 * theta * (1 + rho * phi * m + sqrt(x^2 + 1 - rho^2))
  }
  loss <- function(par) {
    rho <- tanh(par[1])
    eta <- exp(par[2])
    g   <- plogis(par[3])  # gamma in (0,1) (Heston-like exponent range)
    w_obs <- dfp$implied_volatility^2 * dfp$tau
    th    <- theta_fun(dfp$tau)
    w_fit <- ssvi_w(dfp$m, th, rho, eta, g)
    sum((w_fit - w_obs)^2) +
      1e-6 * (par[1]^2 + par[2]^2 + par[3]^2)  # tiny ridge
  }
  init <- c(atanh(-0.3), log(1.0), qlogis(0.5))
  opt  <- stats::optim(init, loss, method = "L-BFGS-B",
                       control = list(maxit = 500))
  rho_hat   <- tanh(opt$par[1])
  eta_hat   <- exp(opt$par[2])
  gamma_hat <- plogis(opt$par[3])

  # IV RMSE
  th_obs <- theta_fun(dfp$tau)
  w_fit_obs <- ssvi_w(dfp$m, th_obs, rho_hat, eta_hat, gamma_hat)
  iv_fit    <- sqrt(pmax(w_fit_obs, 1e-8) / pmax(dfp$tau, 1e-8))
  iv_rmse   <- sqrt(mean((iv_fit - dfp$implied_volatility)^2))

  # Build dense call matrix on (K, tau) grid, then Dupire
  K_grid   <- seq(spot_val * 0.7, spot_val * 1.3, length.out = K_grid_n)
  tau_grid <- seq(max(min(tau_unique), 1e-3),
                  max(tau_unique), length.out = tau_grid_n)
  rate_by_tau <- stats::aggregate(cbind(r_d, r_f) ~ tau, data = dfp, FUN = mean)
  r_d_vec <- approx(rate_by_tau$tau, rate_by_tau$r_d, tau_grid, rule = 2)$y
  r_f_vec <- approx(rate_by_tau$tau, rate_by_tau$r_f, tau_grid, rule = 2)$y

  call_mat <- matrix(NA_real_, nrow = K_grid_n, ncol = tau_grid_n)
  for (j in seq_along(tau_grid)) {
    tj <- tau_grid[j]; th_j <- theta_fun(tj)
    fwd_j <- spot_val * exp((r_d_vec[j] - r_f_vec[j]) * tj)
    m_j   <- log(K_grid / fwd_j)
    w_j   <- ssvi_w(m_j, th_j, rho_hat, eta_hat, gamma_hat)
    iv_j  <- sqrt(pmax(w_j, 1e-8) / max(tj, 1e-8))
    call_mat[, j] <- .bs_call(spot_val, K_grid, tj, r_d_vec[j], r_f_vec[j], iv_j)
  }
  lv_mat <- .dupire_from_calls(call_mat, K_grid, tau_grid, r_d_vec, r_f_vec)

  list(lv_mat = lv_mat, K_grid = K_grid, tau_grid = tau_grid,
       iv_rmse = iv_rmse, method = "SSVI + Dupire",
       params = list(rho = rho_hat, eta = eta_hat, gamma = gamma_hat,
                     converged = opt$convergence == 0))
}


#' Reconstruct a European LV via 2D smoothing spline + Dupire
#'
#' Fits a tensor-product smoothing spline to total variance w = sigma^2 * tau
#' as a function of log-moneyness and sqrt(tau), then applies Dupire. Uses
#' \code{mgcv::gam} with a cubic spline basis. Fast, non-parametric, no
#' explicit arbitrage constraints (but smoothness usually prevents gross
#' violations).
#'
#' @inheritParams reconstruct_european_lv_ssvi
#' @param k_spatial,k_temporal Basis dimensions for the spline (higher = more
#'   flexible, default 5x5).
#' @param basis Smoothing basis passed to \code{mgcv::te} / \code{mgcv::s}.
#'   Options: \code{"cr"} (cubic regression, tensor-product, default),
#'   \code{"tp"} (thin-plate regression — isotropic, better for
#'   non-uniformly distributed observations), \code{"tp_iso"} (thin-plate
#'   on the joint \code{(m, sqrt_tau)} plane via \code{s()} — the classic
#'   thin-plate surface).
#' @return Same schema as \code{\link{reconstruct_european_lv_ssvi}}.
#' @export
reconstruct_european_lv_spline <- function(data, u_min, u_max, t_min, t_max,
                                           n_u, n_t,
                                           K_grid_n = 101, tau_grid_n = 80,
                                           k_spatial = 5, k_temporal = 5,
                                           basis = c("cr", "tp", "tp_iso")) {
  basis <- match.arg(basis)
  if (!requireNamespace("mgcv", quietly = TRUE))
    stop("reconstruct_european_lv_spline requires the mgcv package.")
  spot_val <- median(data$spot)
  dfp <- within(data, {
    fwd <- spot * exp((r_d - r_f) * tau)
    m   <- log(k / fwd)
    sqrt_tau <- sqrt(tau)
    w_obs    <- implied_volatility^2 * tau
  })
  tau_unique <- sort(unique(dfp$tau))

  k_spatial  <- min(k_spatial, length(unique(dfp$m)) - 1L)
  k_temporal <- min(k_temporal, length(unique(dfp$sqrt_tau)) - 1L)
  te <- mgcv::te; s <- mgcv::s
  fit <- switch(
    basis,
    # tensor-product of two 1-D cubic regression splines (default)
    cr = mgcv::gam(w_obs ~ te(m, sqrt_tau, k = c(k_spatial, k_temporal),
                              bs = c("cr", "cr")),
                   data = dfp, method = "REML"),
    # tensor-product of two thin-plate regression splines — isotropic in each
    # marginal axis, tensor structure to decouple scales
    tp = mgcv::gam(w_obs ~ te(m, sqrt_tau, k = c(k_spatial, k_temporal),
                              bs = c("tp", "tp")),
                   data = dfp, method = "REML"),
    # classical joint thin-plate spline on (m, sqrt_tau) plane
    tp_iso = mgcv::gam(w_obs ~ s(m, sqrt_tau, k = k_spatial * k_temporal,
                                 bs = "tp"),
                       data = dfp, method = "REML")
  )

  # In-sample IV fit
  w_hat <- predict(fit, newdata = dfp)
  iv_fit <- sqrt(pmax(w_hat, 1e-8) / pmax(dfp$tau, 1e-8))
  iv_rmse <- sqrt(mean((iv_fit - dfp$implied_volatility)^2))

  # Dense (K, tau) grid
  K_grid   <- seq(spot_val * 0.7, spot_val * 1.3, length.out = K_grid_n)
  tau_grid <- seq(max(min(tau_unique), 1e-3),
                  max(tau_unique), length.out = tau_grid_n)
  rate_by_tau <- stats::aggregate(cbind(r_d, r_f) ~ tau, data = dfp, FUN = mean)
  r_d_vec <- approx(rate_by_tau$tau, rate_by_tau$r_d, tau_grid, rule = 2)$y
  r_f_vec <- approx(rate_by_tau$tau, rate_by_tau$r_f, tau_grid, rule = 2)$y

  call_mat <- matrix(NA_real_, K_grid_n, tau_grid_n)
  for (j in seq_along(tau_grid)) {
    tj  <- tau_grid[j]
    fwd <- spot_val * exp((r_d_vec[j] - r_f_vec[j]) * tj)
    m_j <- log(K_grid / fwd)
    w_j <- predict(fit, newdata = data.frame(m = m_j, sqrt_tau = sqrt(tj)))
    w_j <- pmax(w_j, 1e-8)
    iv_j <- sqrt(w_j / max(tj, 1e-8))
    call_mat[, j] <- .bs_call(spot_val, K_grid, tj, r_d_vec[j], r_f_vec[j], iv_j)
  }
  lv_mat <- .dupire_from_calls(call_mat, K_grid, tau_grid, r_d_vec, r_f_vec)

  list(lv_mat = lv_mat, K_grid = K_grid, tau_grid = tau_grid,
       iv_rmse = iv_rmse,
       method = sprintf("2D spline-in-w (%s) + Dupire", basis),
       params = list(edf = sum(fit$edf), gcv = fit$gcv.ubre,
                     k_spatial = k_spatial, k_temporal = k_temporal,
                     basis = basis))
}


#' Reconstruct a European LV via Andreasen-Huge one-step interpolation
#'
#' Andreasen & Huge (2011) calibrate \eqn{\sigma(K, T_j)} per maturity by
#' requiring that one implicit Crank-Nicolson step of Dupire's forward PDE
#' from \eqn{C(K, T_{j-1})} reproduces \eqn{C(K, T_j)}. With a piecewise-
#' constant-in-K volatility per slice, each slice is a tridiagonal linear
#' system that can be solved directly. Here we use a low-parameter slice
#' (piecewise linear in log-moneyness) calibrated by L-BFGS-B so we don't
#' need to implement the fully implicit solver from scratch.
#'
#' @inheritParams reconstruct_european_lv_ssvi
#' @param n_sigma_nodes Number of piecewise-linear nodes for sigma(K) per
#'   slice. 3 is sensible for shallow smiles, 5 for pronounced ones.
#' @return Same schema as \code{\link{reconstruct_european_lv_ssvi}}.
#' @export
reconstruct_european_lv_andreasen_huge <- function(data, u_min, u_max, t_min,
                                                   t_max, n_u, n_t,
                                                   K_grid_n = 101,
                                                   tau_grid_n = 80,
                                                   n_sigma_nodes = 5) {
  spot_val <- median(data$spot)
  if (is.null(data$price) || all(is.na(data$price))) {
    stop("reconstruct_european_lv_andreasen_huge() requires a 'price' column ",
         "of observed option prices; only 'implied_volatility' was supplied. ",
         "Convert IVs to prices first, or use an implied-vol-based route such ",
         "as reconstruct_european_lv_dupire()/_ssvi()/_spline().")
  }
  dfp <- within(data, {
    fwd <- spot * exp((r_d - r_f) * tau)
    m   <- log(k / fwd)
  })
  tau_unique <- sort(unique(dfp$tau))

  # For each maturity, fit a piecewise-linear sigma(m) in log-moneyness that
  # reproduces the observed market prices via a forward one-step Dupire.
  # Here we shortcut by minimising option-price error directly with BS pricing
  # at the fitted IV implied by the LV at that slice (a valid approximation
  # for a single-period step per maturity). The fitted slice values are then
  # stored and interpolated across tau for the dense grid.
  K_grid   <- seq(spot_val * 0.7, spot_val * 1.3, length.out = K_grid_n)
  tau_grid <- seq(max(min(tau_unique), 1e-3),
                  max(tau_unique), length.out = tau_grid_n)
  rate_by_tau <- stats::aggregate(cbind(r_d, r_f) ~ tau, data = dfp, FUN = mean)
  r_d_vec <- approx(rate_by_tau$tau, rate_by_tau$r_d, tau_grid, rule = 2)$y
  r_f_vec <- approx(rate_by_tau$tau, rate_by_tau$r_f, tau_grid, rule = 2)$y

  # Per-slice calibration of piecewise-linear sigma in log-moneyness
  slice_params <- lapply(tau_unique, function(tj) {
    sl <- dfp[dfp$tau == tj, ]
    r_d_j <- mean(sl$r_d); r_f_j <- mean(sl$r_f)
    m_nodes <- seq(quantile(sl$m, 0.02),
                   quantile(sl$m, 0.98),
                   length.out = n_sigma_nodes)
    sigma_init <- rep(median(sl$implied_volatility), n_sigma_nodes)
    loss_slice <- function(sigma_nodes) {
      sigma_at_m <- approx(m_nodes, sigma_nodes, sl$m, rule = 2)$y
      sigma_at_m <- pmax(sigma_at_m, 1e-4)
      model_price <- .bs_call(sl$spot, sl$k, sl$tau, r_d_j, r_f_j, sigma_at_m)
      sum((model_price - sl$price)^2) * 1e6
    }
    fit <- stats::optim(sigma_init, loss_slice, method = "L-BFGS-B",
                        lower = 0.001, upper = 2,
                        control = list(maxit = 200))
    list(tau = tj, m_nodes = m_nodes, sigma_nodes = fit$par,
         r_d = r_d_j, r_f = r_f_j)
  })

  # Evaluate fitted IV at observation points for in-sample RMSE
  iv_fit <- sapply(seq_len(nrow(dfp)), function(i) {
    row <- dfp[i, ]
    sp  <- slice_params[[which(tau_unique == row$tau)]]
    approx(sp$m_nodes, sp$sigma_nodes, row$m, rule = 2)$y
  })
  iv_rmse <- sqrt(mean((iv_fit - dfp$implied_volatility)^2))

  # Build dense call matrix: interpolate (m_nodes, sigma_nodes) per tau, then
  # interpolate across tau for the target tau_grid.
  call_mat <- matrix(NA_real_, K_grid_n, tau_grid_n)
  for (j in seq_along(tau_grid)) {
    tj <- tau_grid[j]
    # interpolate params to tj
    idx_lo <- findInterval(tj, tau_unique, all.inside = TRUE)
    idx_hi <- min(idx_lo + 1L, length(tau_unique))
    w <- if (idx_hi == idx_lo) 0 else
      (tj - tau_unique[idx_lo]) / (tau_unique[idx_hi] - tau_unique[idx_lo])
    sp_lo <- slice_params[[idx_lo]]; sp_hi <- slice_params[[idx_hi]]
    # align nodes (same n_sigma_nodes by construction)
    m_axis <- (1 - w) * sp_lo$m_nodes + w * sp_hi$m_nodes
    sig_ax <- (1 - w) * sp_lo$sigma_nodes + w * sp_hi$sigma_nodes
    fwd <- spot_val * exp((r_d_vec[j] - r_f_vec[j]) * tj)
    m_j <- log(K_grid / fwd)
    iv_j <- approx(m_axis, sig_ax, m_j, rule = 2)$y
    iv_j <- pmax(iv_j, 1e-4)
    call_mat[, j] <- .bs_call(spot_val, K_grid, tj, r_d_vec[j], r_f_vec[j], iv_j)
  }
  lv_mat <- .dupire_from_calls(call_mat, K_grid, tau_grid, r_d_vec, r_f_vec)

  list(lv_mat = lv_mat, K_grid = K_grid, tau_grid = tau_grid,
       iv_rmse = iv_rmse,
       method = "Andreasen-Huge (piecewise-linear per slice)",
       params = list(n_sigma_nodes = n_sigma_nodes,
                     n_slices = length(slice_params)))
}
