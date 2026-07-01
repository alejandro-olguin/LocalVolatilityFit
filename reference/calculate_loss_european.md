# Calibration loss for European local-volatility surfaces (IV-space)

Computes a weighted sum of squared implied-volatility errors for a batch
of European options priced under a shared local-volatility surface, with
an optional Tikhonov smoothness penalty on `sigma`. Designed for use
inside an outer optimiser during LV calibration.

## Usage

``` r
calculate_loss_european(
  price,
  w,
  spot,
  k,
  tau,
  r_d,
  r_f,
  sigma,
  type,
  u_min,
  u_max,
  n_u,
  n_t,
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

- r_f:

  Numeric vector of foreign / cost-of-carry rates.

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

- tikhonov_weight:

  Weight of the roughness penalty (\>= 0, default 0).

## Value

Scalar loss value.

## Details

For each option with positive weight, implied vols are extracted for
both the model and market prices via Newton-Raphson (with bisection
fallback). Loss is `1e6 * sum(w * (iv_model - iv_market)^2)`; rows whose
IV extraction fails fall back to a price-space term. The Tikhonov term
is added as `tikhonov_weight * mean((d sigma)^2)` over horizontal and
vertical first differences. Pricing is delegated to
[`LocalVolatility::batch_price_european_lv`](https://rdrr.io/pkg/LocalVolatility/man/batch_price_european_lv.html).
