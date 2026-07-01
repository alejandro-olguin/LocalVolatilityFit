# Calibration framework for local volatility surfaces.
#
# Layer map:
#   calculate_loss_*()            C++ in src/loss_functions.cpp (exported)
#   loss_function_*()             R wrappers that interpolate knots -> sigma grid
#                                 and delegate to the C++ loss.
#   gradient_loss_function_*()    Central-difference gradient of the R wrappers.
#   reconstruct_*_local_volatility() L-BFGS-B driver over the knot vector.


# ---- Knot / grid helpers ----------------------------------------------------

#' Derive knot grid dimensions from observation count and maturities
#'
#' @param n_obs Number of observations in the calibration set.
#' @param tau Vector of unique maturities (any order).
#' @return A list with integer fields \code{u_points} and \code{t_points}.
#' @export
get_knot_points_xy <- function(n_obs, tau) {
  t_points <- length(tau)
  # At least 2 spatial knots: akima::bicubic needs the knot-matrix row count to
  # match the length of the u-axis, and a single knot cannot span the domain.
  u_points <- max(2L, floor(n_obs / t_points))
  list(u_points = u_points,
       t_points = t_points)
}

#' Build knot coordinates on the asset / time axes
#'
#' @param n_obs Number of observations.
#' @param tau Maturities (years).
#' @param u_min,u_max Asset-grid bounds.
#' @return A list with numeric vectors \code{u} (spatial knots) and \code{t}
#'   (time knots).
#' @export
get_knots_xy <- function(n_obs, tau, u_min, u_max) {
  t_knots <- sort(unique(tau))
  knot_points_xy <- get_knot_points_xy(n_obs, t_knots)
  u_lo <- min(u_min, u_max)
  u_hi <- max(u_min, u_max)
  u_knots <- seq(from = u_lo, to = u_hi,
                 length.out = max(2L, knot_points_xy$u_points))
  list(u = u_knots, t = t_knots)
}

#' Reshape a flat knot vector into a u x t matrix
#'
#' Reshapes the flat knot vector optimised by the L-BFGS-B drivers back into a
#' `u_points` x `t_points` matrix, with the spatial (asset) axis varying down
#' the rows and the time axis across the columns.
#'
#' @param knots_z Flat numeric vector of knot-plane sigma values, laid out in
#'   column-major order (spatial axis fastest).
#' @param knot_points_xy List with integer fields `u_points` and `t_points`,
#'   as returned by [get_knot_points_xy()].
#' @return A numeric matrix with `u_points` rows and `t_points` columns.
#' @seealso [get_knot_points_xy()], [rename_knots_matrix()]
#' @export
get_knots_z_as_matrix <- function(knots_z, knot_points_xy) {
  matrix(knots_z,
         nrow = knot_points_xy$u_points,
         ncol = knot_points_xy$t_points)
}

#' Label the rows and columns of a knot matrix
#'
#' Attaches the asset-knot coordinates as row names and the maturity-knot
#' coordinates as column names, purely to aid inspection and plotting of a
#' fitted knot surface.
#'
#' @param knots_z_matrix Numeric knot matrix (u x t), e.g. from
#'   [get_knots_z_as_matrix()].
#' @param knots_xy List with numeric vectors `u` (spatial knots) and `t` (time
#'   knots), as returned by [get_knots_xy()].
#' @return The input matrix with `rownames` set to `knots_xy$u` and `colnames`
#'   set to `knots_xy$t`.
#' @seealso [get_knots_xy()], [get_knots_z_as_matrix()]
#' @export
rename_knots_matrix <- function(knots_z_matrix, knots_xy) {
  colnames(knots_z_matrix) <- knots_xy$t
  rownames(knots_z_matrix) <- knots_xy$u
  knots_z_matrix
}

#' Interpolate a knot surface onto a dense pricing grid
#'
#' Uses bicubic interpolation and clamps sigma into \code{[1e-4, 100]} for
#' downstream PDE stability. Query points outside the knot domain are
#' flat-extrapolated (query coords are clamped to the knot range before
#' calling \code{akima::bicubic}, so the boundary knot values are used
#' instead of a spline extrapolation that may over/undershoot wildly).
#'
#' @param knots_z Knot matrix (u x t).
#' @param knots_xy List with \code{u} and \code{t} coordinate vectors.
#' @param grid_xy Long-format data frame / tibble with columns \code{u} and
#'   \code{t} for the pricing grid (as returned by \code{\link{get_grid_xy}}).
#' @return A numeric matrix of sigma values, rows indexed by u, columns by t.
#' @export
get_local_volatility <- function(knots_z, knots_xy, grid_xy) {
  # Flat extrapolation: clamp query coords to the knot domain so grid points
  # outside [min(knot), max(knot)] receive the boundary knot value rather than
  # a spline extrapolation. This matters for calibration, where knots cover
  # only the data-supported strike range but the pricing grid spans a much
  # wider PDE domain — un-clamped, extrapolation knots wander freely because
  # no market data constrains them and the surface becomes pathological.
  u_lo <- knots_xy$u[1L]
  u_hi <- knots_xy$u[length(knots_xy$u)]
  t_lo <- knots_xy$t[1L]
  t_hi <- knots_xy$t[length(knots_xy$t)]
  u_q  <- pmin(pmax(grid_xy$u, u_lo), u_hi)
  t_q  <- pmin(pmax(grid_xy$t, t_lo), t_hi)

  bic <- akima::bicubic(x  = knots_xy$u,
                        y  = knots_xy$t,
                        z  = knots_z,
                        x0 = u_q,
                        y0 = t_q)

  # `grid_xy` comes from tidyr::expand_grid(u, t), so the u coordinate varies
  # slowest — fill the output matrix row-by-row (byrow = TRUE) to recover
  # sigma[i, j] = sigma(u_i, t_j). This avoids the reshape2::acast formula
  # machinery that dominated the pre-optimization profile.
  u_grid <- attr(grid_xy, "u_grid")
  t_grid <- attr(grid_xy, "t_grid")
  nu <- if (!is.null(u_grid)) length(u_grid) else length(unique(grid_xy$u))
  nt <- if (!is.null(t_grid)) length(t_grid) else length(unique(grid_xy$t))

  sigma_mat <- matrix(bic$z, nrow = nu, ncol = nt, byrow = TRUE)

  sigma_floor <- 1e-4
  sigma_cap   <- 100
  pmin(pmax(sigma_mat, sigma_floor), sigma_cap)
}

#' Interpolate a flat knot vector onto the pricing grid
#'
#' Convenience wrapper that reshapes a flat knot vector into a knot matrix and
#' interpolates it onto the dense pricing grid via [get_local_volatility()].
#' This is the sigma-building step used inside the calibration loss wrappers.
#'
#' @param sigma_knots Flat numeric vector of knot-plane sigma values.
#' @param knot_points_xy List with integer fields `u_points` and `t_points`,
#'   as returned by [get_knot_points_xy()].
#' @param knots_xy List with numeric vectors `u` and `t`, as returned by
#'   [get_knots_xy()].
#' @param grid_xy Long-format pricing grid from [get_grid_xy()].
#' @return A numeric sigma matrix on the pricing grid (rows indexed by asset,
#'   columns by time), clamped into `[1e-4, 100]`.
#' @seealso [get_local_volatility()], [get_grid_xy()]
#' @export
get_sigma_interpolated <- function(sigma_knots, knot_points_xy, knots_xy, grid_xy) {
  knots_matrix <- get_knots_z_as_matrix(sigma_knots, knot_points_xy)
  get_local_volatility(knots_matrix, knots_xy, grid_xy)
}

#' Pricing-grid coordinates in long form
#'
#' @param u_min,u_max Asset bounds.
#' @param t_min,t_max Time bounds.
#' @param n_u,n_t Number of spatial / time intervals (grid has \code{n_u + 1}
#'   and \code{n_t + 1} nodes respectively).
#' @return A tibble with columns \code{u} and \code{t} over the Cartesian
#'   product of the two axes. The raw axis vectors are also attached as
#'   \code{u_grid} and \code{t_grid} attributes so downstream interpolators
#'   can skip re-deriving them.
#' @export
get_grid_xy <- function(u_min, u_max, t_min, t_max, n_u, n_t) {
  u_grid <- seq(u_min, u_max, length = n_u + 1)
  t_grid <- seq(t_min, t_max, length = n_t + 1)
  out <- tidyr::expand_grid(u = u_grid, t = t_grid)
  attr(out, "u_grid") <- u_grid
  attr(out, "t_grid") <- t_grid
  out
}


# ---- R-side loss wrappers ---------------------------------------------------

#' American LV calibration loss (R wrapper)
#'
#' Interpolates a flat knot vector onto the pricing grid and delegates to the
#' C++ \code{\link{calculate_loss_american}}. Supports an optional anchor-to-prior
#' penalty to stabilise the optimiser around an initial guess.
#'
#' @param sigma_knots Flat vector of knot-plane sigma values.
#' @param data Data frame with columns \code{price, w, spot, k, tau, r_d, q, type}.
#' @param knot_points_xy,knots_xy,grid_xy Outputs of \code{\link{get_knot_points_xy}},
#'   \code{\link{get_knots_xy}}, \code{\link{get_grid_xy}}.
#' @param u_min,u_max,n_u,n_t Pricing grid geometry.
#' @param lambda,tolerance American penalty-iteration controls.
#' @param tikhonov_weight Roughness penalty weight (>= 0).
#' @param anchor_weight,sigma_anchor Optional mean-squared penalty pulling the
#'   current sigma toward \code{sigma_anchor}. Both must be supplied to activate.
#' @return Scalar loss.
#' @export
loss_function_american <- function(sigma_knots,
                                   data,
                                   knot_points_xy,
                                   knots_xy,
                                   grid_xy,
                                   u_min,
                                   u_max,
                                   n_u,
                                   n_t,
                                   lambda,
                                   tolerance,
                                   tikhonov_weight,
                                   anchor_weight = 0,
                                   sigma_anchor  = NULL) {
  sigma <- get_sigma_interpolated(sigma_knots, knot_points_xy, knots_xy, grid_xy)
  base_loss <- calculate_loss_american(
    price           = data$price,
    w               = data$w,
    spot            = data$spot,
    k               = data$k,
    tau             = data$tau,
    r_d             = data$r_d,
    q               = data$q,
    sigma           = sigma,
    type            = data$type,
    u_min           = u_min,
    u_max           = u_max,
    n_u             = n_u,
    n_t             = n_t,
    lambda          = lambda,
    tolerance       = tolerance,
    tikhonov_weight = tikhonov_weight
  )
  if (is.numeric(anchor_weight) && anchor_weight > 0 && !is.null(sigma_anchor)) {
    pen_anchor <- mean((sigma - sigma_anchor)^2)
    return(base_loss + anchor_weight * pen_anchor)
  }
  base_loss
}

#' European LV calibration loss (R wrapper)
#'
#' @inheritParams loss_function_american
#' @param data Data frame with columns \code{price, w, spot, k, tau, r_d, r_f, type}.
#' @return Scalar loss.
#' @export
loss_function_european <- function(sigma_knots,
                                   data,
                                   knot_points_xy,
                                   knots_xy,
                                   grid_xy,
                                   u_min,
                                   u_max,
                                   n_u,
                                   n_t,
                                   tikhonov_weight,
                                   anchor_weight = 0,
                                   sigma_anchor  = NULL) {
  sigma <- get_sigma_interpolated(sigma_knots, knot_points_xy, knots_xy, grid_xy)
  base_loss <- calculate_loss_european(
    price           = data$price,
    w               = data$w,
    spot            = data$spot,
    k               = data$k,
    tau             = data$tau,
    r_d             = data$r_d,
    r_f             = data$r_f,
    sigma           = sigma,
    type            = data$type,
    u_min           = u_min,
    u_max           = u_max,
    n_u             = n_u,
    n_t             = n_t,
    tikhonov_weight = tikhonov_weight
  )
  if (is.numeric(anchor_weight) && anchor_weight > 0 && !is.null(sigma_anchor)) {
    pen_anchor <- mean((sigma - sigma_anchor)^2)
    return(base_loss + anchor_weight * pen_anchor)
  }
  base_loss
}


# ---- Gradients (central differences) ----------------------------------------

#' Relative central-difference step size
#'
#' Scales the finite-difference step with the magnitude of the knot value so
#' the perturbation stays meaningful for both small and large sigmas.
#'
#' @param value Numeric knot value being perturbed.
#' @param h Relative step size.
#' @return Absolute step `h * (1 + |value|)`.
#' @noRd
.shock_step <- function(value, h) h * (1 + abs(value))

#' Resolve a safe `mc.cores` value
#'
#' Normalises a user-supplied core count to a valid positive integer, forcing
#' single-threaded behaviour on Windows (no `fork()`) or when the request is
#' missing / invalid, so callers get deterministic execution unless they
#' explicitly opt into parallelism.
#'
#' @param mc.cores Requested number of worker processes, or `NULL`.
#' @return A positive integer core count (`1L` when parallelism is unavailable).
#' @noRd
.resolve_mc_cores <- function(mc.cores) {
  if (is.null(mc.cores)) return(1L)
  mc.cores <- as.integer(mc.cores)
  if (is.na(mc.cores) || mc.cores < 1L) return(1L)
  if (.Platform$OS.type == "windows") return(1L)
  max(1L, mc.cores)
}

#' Map a scalar function over `seq_len(n)`, optionally in parallel
#'
#' Evaluates `fn(i)` for `i` in `1:n`, using [parallel::mclapply()] when
#' `mc.cores > 1`. Each index is independent — the batch pricer's `std::thread`
#' parallelism lives inside each fork, so there is no shared-state contention
#' and results are identical to the serial path.
#'
#' @param n Integer upper bound of the index sequence.
#' @param fn Function of a single integer index returning a scalar numeric.
#' @param mc.cores Number of worker processes (>= 1).
#' @return Numeric vector of length `n`.
#' @noRd
.parallel_index_map <- function(n, fn, mc.cores) {
  if (mc.cores <= 1L) {
    return(vapply(seq_len(n), fn, numeric(1)))
  }
  out <- parallel::mclapply(seq_len(n), fn, mc.cores = mc.cores, mc.preschedule = TRUE)
  unlist(out, use.names = FALSE)
}

#' Central-difference gradient of the American loss
#'
#' Each knot's perturbation is independent, so when \code{mc.cores > 1} the
#' gradient is evaluated in parallel with \code{parallel::mclapply}. Each
#' worker process gets its own copy of the batch pricer's thread pool so
#' there is no contention; results are bit-identical to the serial path.
#'
#' @inheritParams loss_function_american
#' @param h Relative finite-difference step. Absolute step is \code{h * (1 + |x|)}.
#' @param mc.cores Number of parallel worker processes. Defaults to 1 (serial).
#'   Ignored on Windows (no fork()).
#' @return Numeric vector, same length as \code{sigma_knots}.
#' @export
gradient_loss_function_american <- function(sigma_knots,
                                            data,
                                            knot_points_xy,
                                            knots_xy,
                                            grid_xy,
                                            u_min,
                                            u_max,
                                            n_u,
                                            n_t,
                                            lambda,
                                            tolerance,
                                            tikhonov_weight,
                                            anchor_weight = 0,
                                            sigma_anchor  = NULL,
                                            h = 1e-5,
                                            mc.cores = 1L) {
  mc <- .resolve_mc_cores(mc.cores)
  knots <- sigma_knots
  shock_one <- function(i) {
    hi <- .shock_step(knots[i], h)
    v_plus  <- knots; v_plus[i]  <- v_plus[i]  + hi
    v_minus <- knots; v_minus[i] <- v_minus[i] - hi
    f_plus  <- loss_function_american(v_plus,  data, knot_points_xy, knots_xy, grid_xy,
                                      u_min, u_max, n_u, n_t, lambda, tolerance,
                                      tikhonov_weight,
                                      anchor_weight = anchor_weight,
                                      sigma_anchor  = sigma_anchor)
    f_minus <- loss_function_american(v_minus, data, knot_points_xy, knots_xy, grid_xy,
                                      u_min, u_max, n_u, n_t, lambda, tolerance,
                                      tikhonov_weight,
                                      anchor_weight = anchor_weight,
                                      sigma_anchor  = sigma_anchor)
    (f_plus - f_minus) / (2 * hi)
  }
  .parallel_index_map(length(knots), shock_one, mc)
}

#' Central-difference gradient of the European loss
#'
#' See \code{\link{gradient_loss_function_american}} for parallelisation notes.
#'
#' @inheritParams loss_function_european
#' @param h Relative finite-difference step.
#' @param mc.cores Number of parallel worker processes. Defaults to 1 (serial).
#' @return Numeric vector, same length as \code{sigma_knots}.
#' @export
gradient_loss_function_european <- function(sigma_knots,
                                            data,
                                            knot_points_xy,
                                            knots_xy,
                                            grid_xy,
                                            u_min,
                                            u_max,
                                            n_u,
                                            n_t,
                                            tikhonov_weight,
                                            anchor_weight = 0,
                                            sigma_anchor  = NULL,
                                            h = 1e-5,
                                            mc.cores = 1L) {
  mc <- .resolve_mc_cores(mc.cores)
  knots <- sigma_knots
  shock_one <- function(i) {
    hi <- .shock_step(knots[i], h)
    v_plus  <- knots; v_plus[i]  <- v_plus[i]  + hi
    v_minus <- knots; v_minus[i] <- v_minus[i] - hi
    f_plus  <- loss_function_european(v_plus,  data, knot_points_xy, knots_xy, grid_xy,
                                      u_min, u_max, n_u, n_t, tikhonov_weight,
                                      anchor_weight = anchor_weight,
                                      sigma_anchor  = sigma_anchor)
    f_minus <- loss_function_european(v_minus, data, knot_points_xy, knots_xy, grid_xy,
                                      u_min, u_max, n_u, n_t, tikhonov_weight,
                                      anchor_weight = anchor_weight,
                                      sigma_anchor  = sigma_anchor)
    (f_plus - f_minus) / (2 * hi)
  }
  .parallel_index_map(length(knots), shock_one, mc)
}


# ---- High-level reconstruction drivers --------------------------------------

#' Reconstruct an American local-volatility surface from market prices
#'
#' Calibrates a knot-based LV surface via L-BFGS-B, minimising
#' \code{\link{loss_function_american}} (price-space loss + Tikhonov penalty).
#'
#' @param data Data frame with columns \code{price, w, spot, k, tau, r_d, q, type}.
#' @param initial_guess Scalar initial sigma value used to seed the knot vector.
#' @param u_min,u_max,t_min,t_max,n_u,n_t Pricing grid geometry.
#' @param lambda,tolerance American penalty-iteration controls.
#' @param tikhonov_weight Roughness penalty weight (>= 0).
#' @param anchor_weight Optional anchor-to-prior penalty applied against
#'   \code{initial_guess} interpolated onto the grid.
#' @param lower,upper Box constraints on sigma knots.
#' @param maxit L-BFGS-B iteration cap.
#' @param trace L-BFGS-B verbosity (0 = silent, 1 = terse).
#' @param u_min_knot,u_max_knot Optional asset-axis bounds for the knot grid.
#'   Default to `u_min` / `u_max` (knots span the full PDE domain). Set these to
#'   concentrate knots on the data-supported strike range; see Details for the
#'   non-identifiability caveat.
#' @param n_u_knot Optional integer overriding the number of spatial knots.
#'   Defaults to `floor(nrow(data) / n_maturities)` (floored at 2).
#' @param mc.cores Parallel workers for the finite-difference gradient. Defaults
#'   to \code{max(1, parallel::detectCores() - 1)} on Unix-like systems; ignored
#'   on Windows.
#' @return The list returned by \code{lbfgsb3c::lbfgsb3} (components
#'   \code{par}, \code{value}, \code{convergence}, ...).
#' @export
reconstruct_american_local_volatility <- function(data,
                                                  initial_guess,
                                                  u_min,
                                                  u_max,
                                                  t_min,
                                                  t_max,
                                                  n_u,
                                                  n_t,
                                                  lambda,
                                                  tolerance,
                                                  tikhonov_weight,
                                                  anchor_weight = 0,
                                                  lower = 0.001,
                                                  upper = 5,
                                                  maxit = 1000,
                                                  trace = 1,
                                                  u_min_knot = NULL,
                                                  u_max_knot = NULL,
                                                  n_u_knot = NULL,
                                                  mc.cores = max(1L, parallel::detectCores() - 1L)) {
  n_obs <- nrow(data)
  tau   <- sort(unique(data$tau))
  # Default knot range = PDE domain [u_min, u_max] (backward compatible).
  # Callers who want knots concentrated on the data-supported strike range
  # can opt in via u_min_knot/u_max_knot, and can override the knot count
  # via n_u_knot. Note: data-range knots give a more physically plausible
  # spot slice but can hurt downstream 2D pricing because the European
  # LV calibration is non-identifiable — different smooth surfaces that
  # all match observed prices can produce different 2D path-integrated
  # variance, and the "right" choice depends on the downstream use case.
  if (is.null(u_min_knot)) u_min_knot <- u_min
  if (is.null(u_max_knot)) u_max_knot <- u_max
  grid_xy        <- get_grid_xy(u_min, u_max, t_min, t_max, n_u, n_t)
  t_points <- length(tau)
  u_points <- if (!is.null(n_u_knot)) as.integer(n_u_knot) else floor(n_obs / t_points)
  u_points <- max(2L, u_points)
  knot_points_xy <- list(u_points = u_points, t_points = t_points)
  knots_xy       <- list(
    u = seq(min(u_min_knot, u_max_knot), max(u_min_knot, u_max_knot),
            length.out = max(2L, u_points)),
    t = tau
  )
  sigma_init <- rep(initial_guess,
                    knot_points_xy$u_points * knot_points_xy$t_points)
  sigma_anchor <- if (anchor_weight > 0) {
    get_sigma_interpolated(sigma_init, knot_points_xy, knots_xy, grid_xy)
  } else NULL

  # Closure injects mc.cores into the gradient without changing lbfgsb3's
  # argument-passing contract (it forwards ... to both fn and gr).
  gr_parallel <- function(sigma_knots, data, knot_points_xy, knots_xy, grid_xy,
                          u_min, u_max, n_u, n_t, lambda, tolerance,
                          tikhonov_weight,
                          anchor_weight = 0, sigma_anchor = NULL) {
    gradient_loss_function_american(sigma_knots, data, knot_points_xy, knots_xy,
                                    grid_xy, u_min, u_max, n_u, n_t, lambda,
                                    tolerance, tikhonov_weight,
                                    anchor_weight = anchor_weight,
                                    sigma_anchor  = sigma_anchor,
                                    mc.cores      = mc.cores)
  }

  fit <- lbfgsb3c::lbfgsb3(sigma_init,
                    fn              = loss_function_american,
                    gr              = gr_parallel,
                    data            = data,
                    knot_points_xy  = knot_points_xy,
                    knots_xy        = knots_xy,
                    grid_xy         = grid_xy,
                    u_min           = u_min,
                    u_max           = u_max,
                    n_u             = n_u,
                    n_t             = n_t,
                    lambda          = lambda,
                    tolerance       = tolerance,
                    tikhonov_weight = tikhonov_weight,
                    anchor_weight   = anchor_weight,
                    sigma_anchor    = sigma_anchor,
                    lower           = lower,
                    upper           = upper,
                    control         = list(trace = trace, maxit = maxit))
  # Attach the knot coordinates so callers don't need to rebuild them —
  # critical now that the knot range can differ from the PDE [u_min, u_max].
  fit$knots_xy       <- knots_xy
  fit$knot_points_xy <- knot_points_xy
  fit
}

#' Reconstruct a European local-volatility surface from market prices
#'
#' Calibrates a knot-based LV surface via L-BFGS-B, minimising
#' \code{\link{loss_function_european}} (implied-vol-space loss + Tikhonov penalty).
#'
#' @param data Data frame with columns \code{price, w, spot, k, tau, r_d, r_f, type}.
#' @inheritParams reconstruct_american_local_volatility
#' @return The list returned by \code{lbfgsb3c::lbfgsb3}.
#' @export
reconstruct_european_local_volatility <- function(data,
                                                  initial_guess,
                                                  u_min,
                                                  u_max,
                                                  t_min,
                                                  t_max,
                                                  n_u,
                                                  n_t,
                                                  tikhonov_weight = 0,
                                                  anchor_weight   = 0,
                                                  lower = 0.0001,
                                                  upper = 5,
                                                  maxit = 1000,
                                                  trace = 1,
                                                  u_min_knot = NULL,
                                                  u_max_knot = NULL,
                                                  n_u_knot = NULL,
                                                  mc.cores = max(1L, parallel::detectCores() - 1L)) {
  n_obs <- nrow(data)
  tau   <- sort(unique(data$tau))
  # Default knot range = PDE domain [u_min, u_max] (backward compatible).
  # See reconstruct_american_local_volatility for the rationale on
  # non-identifiability and when to override u_min_knot / u_max_knot /
  # n_u_knot.
  if (is.null(u_min_knot)) u_min_knot <- u_min
  if (is.null(u_max_knot)) u_max_knot <- u_max
  knot_points_xy <- get_knot_points_xy(n_obs = n_obs, tau = tau)
  if (!is.null(n_u_knot)) knot_points_xy$u_points <- max(2L, as.integer(n_u_knot))
  grid_xy        <- get_grid_xy(u_min, u_max, t_min, t_max, n_u, n_t)
  knots_xy       <- list(
    u = seq(min(u_min_knot, u_max_knot), max(u_min_knot, u_max_knot),
            length.out = max(2L, knot_points_xy$u_points)),
    t = sort(unique(tau))
  )
  sigma_init <- rep(initial_guess,
                    knot_points_xy$u_points * knot_points_xy$t_points)
  sigma_anchor <- if (anchor_weight > 0) {
    get_sigma_interpolated(sigma_init, knot_points_xy, knots_xy, grid_xy)
  } else NULL

  gr_parallel <- function(sigma_knots, data, knot_points_xy, knots_xy, grid_xy,
                          u_min, u_max, n_u, n_t, tikhonov_weight,
                          anchor_weight = 0, sigma_anchor = NULL) {
    gradient_loss_function_european(sigma_knots, data, knot_points_xy, knots_xy,
                                    grid_xy, u_min, u_max, n_u, n_t,
                                    tikhonov_weight,
                                    anchor_weight = anchor_weight,
                                    sigma_anchor  = sigma_anchor,
                                    mc.cores      = mc.cores)
  }

  fit <- lbfgsb3c::lbfgsb3(sigma_init,
                    fn              = loss_function_european,
                    gr              = gr_parallel,
                    data            = data,
                    knot_points_xy  = knot_points_xy,
                    knots_xy        = knots_xy,
                    grid_xy         = grid_xy,
                    u_min           = u_min,
                    u_max           = u_max,
                    n_u             = n_u,
                    n_t             = n_t,
                    tikhonov_weight = tikhonov_weight,
                    anchor_weight   = anchor_weight,
                    sigma_anchor    = sigma_anchor,
                    lower           = lower,
                    upper           = upper,
                    control         = list(trace = trace,
                                           factr = 1e-6,
                                           pgtol = 1e-5,
                                           maxit = maxit))
  fit$knots_xy       <- knots_xy
  fit$knot_points_xy <- knot_points_xy
  fit
}
