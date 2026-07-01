# Reconstruct an American local-volatility surface from market prices

Calibrates a knot-based LV surface via L-BFGS-B, minimising
[`loss_function_american`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/loss_function_american.md)
(price-space loss + Tikhonov penalty).

## Usage

``` r
reconstruct_american_local_volatility(
  data,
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
  mc.cores = max(1L, parallel::detectCores() - 1L)
)
```

## Arguments

- data:

  Data frame with columns `price, w, spot, k, tau, r_d, q, type`.

- initial_guess:

  Scalar initial sigma value used to seed the knot vector.

- u_min, u_max, t_min, t_max, n_u, n_t:

  Pricing grid geometry.

- lambda, tolerance:

  American penalty-iteration controls.

- tikhonov_weight:

  Roughness penalty weight (\>= 0).

- anchor_weight:

  Optional anchor-to-prior penalty applied against `initial_guess`
  interpolated onto the grid.

- lower, upper:

  Box constraints on sigma knots.

- maxit:

  L-BFGS-B iteration cap.

- trace:

  L-BFGS-B verbosity (0 = silent, 1 = terse).

- u_min_knot, u_max_knot:

  Optional asset-axis bounds for the knot grid. Default to `u_min` /
  `u_max` (knots span the full PDE domain). Set these to concentrate
  knots on the data-supported strike range; see Details for the
  non-identifiability caveat.

- n_u_knot:

  Optional integer overriding the number of spatial knots. Defaults to
  `floor(nrow(data) / n_maturities)` (floored at 2).

- mc.cores:

  Parallel workers for the finite-difference gradient. Defaults to
  `max(1, parallel::detectCores() - 1)` on Unix-like systems; ignored on
  Windows.

## Value

The list returned by
[`lbfgsb3c::lbfgsb3`](https://nlmixr2.github.io/lbfgsb3c/reference/lbfgsb3c.html)
(components `par`, `value`, `convergence`, ...).
