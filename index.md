# LocalVolatilityFit

Calibration framework for two-dimensional local-volatility models, built
on top of the
[`LocalVolatility`](https://github.com/alejandro-olguin/LocalVolatility)
R package.

The companion package handles pricing (1D/2D PDE, Heston, Monte Carlo);
this package handles **inverse problems** — recovering smooth
local-volatility surfaces from observed option prices — and ships
several calibration routes that are interchangeable behind a common API.

## Installation

Requires the companion pricing package to be installed first:

``` r

# install the companion pricing engine, then this package
# install.packages("remotes")
remotes::install_github("alejandro-olguin/LocalVolatility")
remotes::install_github("alejandro-olguin/LocalVolatilityFit")
```

System requirements: a C++17 compiler, R ≥ 4.1, and the packages `Rcpp`,
`LocalVolatility`, `akima`, `dplyr`, `tidyr`, `tibble`, `mgcv`, and
`lbfgsb3c`.

## What the package provides

### Forward (direct) LV calibration

| Function | Method | Best for |
|----|----|----|
| [`reconstruct_american_local_volatility()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_american_local_volatility.md) | Price-based L-BFGS-B on a bicubic knot grid + Tikhonov regularisation | American options, stock vanillas |
| [`reconstruct_european_local_volatility()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_local_volatility.md) | Same, European PDE | FX vanillas, European options |

### Smile-then-Dupire family

| Function | Surface parameterisation | Reference |
|----|----|----|
| [`reconstruct_european_lv_dupire()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_lv_dupire.md) | Parabolic-in-log-moneyness total-variance slices | classical |
| [`reconstruct_european_lv_ssvi()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_lv_ssvi.md) | SSVI (three global parameters) | Gatheral & Jacquier 2014 |
| [`reconstruct_european_lv_spline()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_lv_spline.md) | 2D tensor-product smoothing spline (`basis = "cr"`, `"tp"`, `"tp_iso"`) | Wood 2003, 2017 |
| [`reconstruct_european_lv_andreasen_huge()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_lv_andreasen_huge.md) | Piecewise-linear per-maturity slice | Andreasen & Huge 2011 |

All routes return the same schema: a list with `lv_mat` (dense
$`K \times \tau`$ local-vol matrix), `K_grid`, `tau_grid`, `iv_rmse`,
`method`, and method-specific `params`.

### Low-level building blocks

- [`get_knots_xy()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_knots_xy.md),
  [`get_grid_xy()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_grid_xy.md),
  [`get_knots_z_as_matrix()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_knots_z_as_matrix.md)
  — grid/knot helpers
- [`get_local_volatility()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_local_volatility.md),
  [`get_sigma_interpolated()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_sigma_interpolated.md)
  — bicubic surface interpolation on the pricing grid
- [`loss_function_american()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/loss_function_american.md),
  [`loss_function_european()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/loss_function_european.md)
  — calibration loss wrappers (R)
- [`calculate_loss_american()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/calculate_loss_american.md),
  [`calculate_loss_european()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/calculate_loss_european.md)
  — fast C++ loss kernels that call `LocalVolatility::batch_price_*`
  internally
- `gradient_loss_function_*()` — parallel finite-difference gradients
  (via [`parallel::mclapply`](https://rdrr.io/r/parallel/mclapply.html))

## Tidy input format

Every calibration function consumes a **tidy** data frame of quotes
(each row is one option quote, each column is one variable), documented
in the `lvfit-data` help topic
([`?"lvfit-data"`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/lvfit-data.md)).
The key columns are `spot`, `k`, `tau`, `r_d`, `r_f` (or `q` for
American), `type`, `implied_volatility`, `price`, and `w` (weight).

## Quick example

``` r

library(LocalVolatility)
library(LocalVolatilityFit)

# `quotes` is a tidy data frame of option quotes (see ?`lvfit-data`)
x_min <- min(quotes$k)
x_max <- max(quotes$k)

# Approach A: SSVI surface + Dupire inversion (fast)
fit_a <- reconstruct_european_lv_ssvi(
  quotes,
  u_min = x_min, u_max = x_max, t_min = 0, t_max = max(quotes$tau),
  n_u = 200, n_t = 350
)

# Approach B: 2D thin-plate spline + Dupire
fit_b <- reconstruct_european_lv_spline(
  quotes,
  u_min = x_min, u_max = x_max, t_min = 0, t_max = max(quotes$tau),
  n_u = 200, n_t = 350,
  basis = "tp"
)

# Approach C: price-based L-BFGS-B on knots (most faithful, slower)
fit_c <- reconstruct_european_local_volatility(
  quotes,
  initial_guess   = 0.15,
  u_min = x_min, u_max = x_max, t_min = 0, t_max = max(quotes$tau),
  n_u = 200, n_t = 350,
  tikhonov_weight = 100,
  maxit = 400
)
```

The
[`vignette("local-volatility-calibration")`](https://alejandro-olguin.github.io/LocalVolatilityFit/articles/local-volatility-calibration.md)
walks through the full workflow on a synthetic market and compares the
routes side by side.

On the BP ADR benchmark (25-Mar-2024, 428 options), the five methods
gave ADR RMSEs in a tight 0.075–0.081 USD band versus 0.171 USD for a
constant-vol benchmark — see the thesis companion repo for the full
comparison.

## Documentation

- Package website (pkgdown):
  <https://alejandro-olguin.github.io/LocalVolatilityFit>
- Getting-started vignette:
  [`vignette("local-volatility-calibration")`](https://alejandro-olguin.github.io/LocalVolatilityFit/articles/local-volatility-calibration.md)
- Changelog:
  [`NEWS.md`](https://alejandro-olguin.github.io/LocalVolatilityFit/NEWS.md)

## License

GPL (≥ 2), matching the `LocalVolatility` companion package.

## Citation

If you use this package please cite:

> Olguín Astudillo, A. (2024). *A Two-Dimensional Local Volatility
> Approach to the Valuation of ADR Options.* Master’s thesis,
> Universidad Adolfo Ibáñez.
