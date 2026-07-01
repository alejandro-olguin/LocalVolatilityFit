# Reconstruct a European LV surface via SSVI + Dupire

Fits the Gatheral-Jacquier (2014) Surface SVI model to the whole vol
surface with three global parameters (rho, eta, gamma). The ATM total
variance theta(tau) is interpolated from the market's ATM IVs. Dupire
inversion then yields a unique local volatility surface consistent with
the fitted IV surface and free of static arbitrage when the Gatheral
conditions eta\*(1+\|rho\|) \<= 2 hold.

## Usage

``` r
reconstruct_european_lv_ssvi(
  data,
  u_min,
  u_max,
  t_min,
  t_max,
  n_u,
  n_t,
  K_grid_n = 101,
  tau_grid_n = 80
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

## Value

List with `lv_mat`, `K_grid`, `tau_grid`, `iv_rmse`, `method`, `params`.
