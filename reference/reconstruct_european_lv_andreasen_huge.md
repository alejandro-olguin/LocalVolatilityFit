# Reconstruct a European LV via Andreasen-Huge one-step interpolation

Andreasen & Huge (2011) calibrate \\\sigma(K, T_j)\\ per maturity by
requiring that one implicit Crank-Nicolson step of Dupire's forward PDE
from \\C(K, T\_{j-1})\\ reproduces \\C(K, T_j)\\. With a piecewise-
constant-in-K volatility per slice, each slice is a tridiagonal linear
system that can be solved directly. Here we use a low-parameter slice
(piecewise linear in log-moneyness) calibrated by L-BFGS-B so we don't
need to implement the fully implicit solver from scratch.

## Usage

``` r
reconstruct_european_lv_andreasen_huge(
  data,
  u_min,
  u_max,
  t_min,
  t_max,
  n_u,
  n_t,
  K_grid_n = 101,
  tau_grid_n = 80,
  n_sigma_nodes = 5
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

- n_sigma_nodes:

  Number of piecewise-linear nodes for sigma(K) per slice. 3 is sensible
  for shallow smiles, 5 for pronounced ones.

## Value

Same schema as
[`reconstruct_european_lv_ssvi`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_lv_ssvi.md).
