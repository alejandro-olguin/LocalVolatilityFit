# Reconstruct a European local-volatility surface via SVI-adjacent Dupire

Principled alternative to
[`reconstruct_european_local_volatility`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_local_volatility.md):
fit a smooth implied-vol surface with a per-maturity quadratic in log
moneyness, then invert Dupire's equation to recover
\\\sigma\_{\text{loc}}(K, T)\\. Unlike price-based optimisation, this
gives a *unique* LV surface consistent with the fitted IV surface — no
local minima, no zebra-stripe pathology.

## Usage

``` r
reconstruct_european_lv_dupire(
  data,
  u_min,
  u_max,
  t_min,
  t_max,
  n_u,
  n_t,
  k_fit_lo = NULL,
  k_fit_hi = NULL,
  n_k_fit = 121L,
  n_tau_fit = 80L,
  sigma_floor = 1e-04,
  sigma_cap = 1
)
```

## Arguments

- data:

  Quote tibble — requires columns
  `spot, k, tau, r_d, r_f, implied_volatility`.

- u_min, u_max:

  Target PDE domain bounds. The returned `sigma` matrix spans this
  range; outside the Dupire working domain the LV is flat-extrapolated
  to the nearest boundary value.

- t_min, t_max:

  Target time domain. `t_min = 0` is typical.

- n_u, n_t:

  Number of spatial / time intervals; the output matrix has dimensions
  `(n_u + 1) x (n_t + 1)`.

- k_fit_lo, k_fit_hi:

  Internal Dupire strike grid bounds. Defaults to `0.5 * spot` and
  `2 * spot` — wide enough to avoid edge artefacts, narrow enough that
  the BS reconstruction is accurate.

- n_k_fit, n_tau_fit:

  Resolution of the internal Dupire grid.

- sigma_floor, sigma_cap:

  Clamp on the output LV.

## Value

List with:

- `sigma` — `(n_u + 1) x (n_t + 1)` LV matrix on the requested PDE grid.

- `iv_rmse` — in-sample IV RMSE of the parabolic fit.

- `params` — parabolic slice parameters.

- `K_grid`, `tau_grid`, `lv_mat` — internal Dupire grid and LV matrix
  (useful for custom interpolation).
