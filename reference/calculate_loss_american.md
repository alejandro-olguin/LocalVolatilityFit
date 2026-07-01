# Calibration loss for American local-volatility surfaces (price-space)

Computes a weighted sum of squared price errors for a batch of American
options priced under a shared local-volatility surface, with an optional
Tikhonov smoothness penalty on `sigma`. Designed for use inside an outer
optimiser (e.g. L-BFGS-B) during LV calibration.

## Usage

``` r
calculate_loss_american(
  price,
  w,
  spot,
  k,
  tau,
  r_d,
  q,
  sigma,
  type,
  u_min,
  u_max,
  n_u,
  n_t,
  lambda,
  tolerance,
  tikhonov_weight = 0
)
```

## Arguments

- price:

  Numeric vector of observed market prices.

- w:

  Numeric vector of non-negative observation weights.

- spot:

  Numeric vector of spot prices.

- k:

  Numeric vector of strike prices.

- tau:

  Numeric vector of times to expiry (years).

- r_d:

  Numeric vector of domestic risk-free rates.

- q:

  Numeric vector of dividend / cost-of-carry rates (plays `r_f` role).

- sigma:

  Local volatility matrix of size `(n_u + 1) x (n_t + 1)`.

- type:

  Character vector, each `"call"` or `"put"`.

- u_min, u_max:

  Asset-grid bounds.

- n_u:

  Number of spatial intervals.

- n_t:

  Number of time steps.

- lambda:

  Penalty parameter for the American early-exercise constraint.

- tolerance:

  Convergence tolerance for the penalty iterations.

- tikhonov_weight:

  Weight of the roughness penalty (\>= 0, default 0).

## Value

Scalar loss value.

## Details

Loss is `1e6 * sum(w * (model - market)^2)` plus
`tikhonov_weight * mean((d sigma)^2)` over horizontal and vertical first
differences of the sigma grid. Non-finite model prices contribute a
bounded penalty rather than `NaN`. Pricing is delegated to
[`LocalVolatility::batch_price_american_lv`](https://rdrr.io/pkg/LocalVolatility/man/batch_price_american_lv.html).
