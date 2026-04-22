# LocalVolatilityFit

Calibration framework for two-dimensional local-volatility models, built on top of the [`LocalVolatility`](https://github.com/alejandro-olguin/LocalVolatility) R package.

The companion package handles pricing (1D/2D PDE, Heston, Monte Carlo); this package handles **inverse problems** — recovering smooth local-volatility surfaces from observed option prices — and ships several calibration routes that are interchangeable behind a common API.

## Installation

Requires the companion pricing package to be installed first:

```r
# install from the two local clones (adjust paths)
install.packages("/path/to/LocalVolatility",    repos = NULL, type = "source")
install.packages("/path/to/LocalVolatilityFit", repos = NULL, type = "source")
```

System requirements: C++17 compiler, R ≥ 3.5, `Rcpp`, `LocalVolatility`, `mgcv`, `akima`, `lbfgsb3c`, `tidyverse`.

## What the package provides

### Forward (direct) LV calibration

| Function | Method | Best for |
|---|---|---|
| `reconstruct_american_local_volatility` | Price-based L-BFGS-B on a bicubic knot grid + Tikhonov regularisation | American options, stock vanillas |
| `reconstruct_european_local_volatility` | Same, European PDE | FX vanillas, European options |

### Smile-then-Dupire family

| Function | Surface parameterisation | Reference |
|---|---|---|
| `reconstruct_european_lv_dupire` | Parabolic-in-log-moneyness total-variance slices | classical |
| `reconstruct_european_lv_ssvi` | SSVI (three global parameters) | Gatheral & Jacquier 2014 |
| `reconstruct_european_lv_spline` | 2D tensor-product smoothing spline (`basis = "cr"`, `"tp"`, `"tp_iso"`) | Wood 2003, 2017 |
| `reconstruct_european_lv_andreasen_huge` | Piecewise-linear per-maturity slice | Andreasen & Huge 2011 |

All return the same schema: a list with `lv_mat` (dense $K \times \tau$ local-vol matrix), `K_grid`, `tau_grid`, `iv_rmse`, `method`, and method-specific `params`.

### Low-level building blocks

- `get_knots_xy`, `get_grid_xy`, `get_knots_z_as_matrix` — grid/knot helpers
- `get_local_volatility`, `get_sigma_interpolated` — bicubic surface interpolation on the pricing grid
- `loss_function_american`, `loss_function_european` — calibration loss wrappers (R)
- `calculate_loss_american`, `calculate_loss_european` — fast C++ loss kernels that call `LocalVolatility::batch_price_*` internally
- `gradient_loss_function_*` — parallel finite-difference gradients (via `parallel::mclapply`)

## Quick example

```r
library(LocalVolatility)
library(LocalVolatilityFit)

# data: a data.frame with columns spot, k, tau, r_d, r_f, type,
#       and (for European) implied_volatility, and (for American) price, w
fx_data <- ...

# Approach A: price-based L-BFGS-B on knots
fit_a <- reconstruct_european_local_volatility(
  fx_data,
  initial_guess   = 0.15,
  u_min = x_min, u_max = x_max, t_min = 0, t_max = max(fx_data$tau),
  n_u = 200, n_t = 350,
  tikhonov_weight = 100,
  maxit = 400
)

# Approach B: SSVI surface + Dupire inversion
fit_b <- reconstruct_european_lv_ssvi(
  fx_data,
  u_min = x_min, u_max = x_max, t_min = 0, t_max = max(fx_data$tau),
  n_u = 200, n_t = 350
)

# Approach C: 2D thin-plate spline + Dupire
fit_c <- reconstruct_european_lv_spline(
  fx_data,
  u_min = x_min, u_max = x_max, t_min = 0, t_max = max(fx_data$tau),
  n_u = 200, n_t = 350,
  basis = "tp"
)
```

On the BP ADR benchmark (25-Mar-2024, 428 options), the five methods gave ADR RMSEs in a tight 0.075–0.081 USD band versus 0.171 USD for a constant-vol benchmark — see the thesis companion repo for the full comparison.

## License

GPL (≥ 2), matching the `LocalVolatility` companion package.

## Citation

If you use this package please cite:

> Olguín Astudillo, A. (2024). *A Two-Dimensional Local Volatility Approach to the Valuation of ADR Options.* Master's thesis, Universidad Adolfo Ibáñez.
