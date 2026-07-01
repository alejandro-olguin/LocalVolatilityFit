# Reconstruct a European LV via 2D smoothing spline + Dupire

Fits a tensor-product smoothing spline to total variance w = sigma^2 \*
tau as a function of log-moneyness and sqrt(tau), then applies Dupire.
Uses [`mgcv::gam`](https://rdrr.io/pkg/mgcv/man/gam.html) with a cubic
spline basis. Fast, non-parametric, no explicit arbitrage constraints
(but smoothness usually prevents gross violations).

## Usage

``` r
reconstruct_european_lv_spline(
  data,
  u_min,
  u_max,
  t_min,
  t_max,
  n_u,
  n_t,
  K_grid_n = 101,
  tau_grid_n = 80,
  k_spatial = 5,
  k_temporal = 5,
  basis = c("cr", "tp", "tp_iso")
)
```

## Arguments

- data:

  Data frame of FX/European option quotes with columns
  `spot, k, tau, r_d, r_f, implied_volatility`.

- u_min, u_max, t_min, t_max, n_u, n_t:

  Pricing-grid geometry (same semantics as
  [`reconstruct_european_lv_dupire`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_lv_dupire.md)).

- K_grid_n:

  Number of K nodes for the internal Dupire grid.

- tau_grid_n:

  Number of tau nodes for the internal Dupire grid.

- k_spatial, k_temporal:

  Basis dimensions for the spline (higher = more flexible, default 5x5).

- basis:

  Smoothing basis passed to
  [`mgcv::te`](https://rdrr.io/pkg/mgcv/man/te.html) /
  [`mgcv::s`](https://rdrr.io/pkg/mgcv/man/s.html). Options: `"cr"`
  (cubic regression, tensor-product, default), `"tp"` (thin-plate
  regression — isotropic, better for non-uniformly distributed
  observations), `"tp_iso"` (thin-plate on the joint `(m, sqrt_tau)`
  plane via `s()` — the classic thin-plate surface).

## Value

Same schema as
[`reconstruct_european_lv_ssvi`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_lv_ssvi.md).
