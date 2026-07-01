# Evaluate a parabolic-slice total-variance / IV surface

Evaluate a parabolic-slice total-variance / IV surface

## Usage

``` r
eval_parabolic_iv(params, m, tau)
```

## Arguments

- params:

  Tibble from
  [`fit_parabolic_iv_slices`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/fit_parabolic_iv_slices.md).

- m:

  Numeric vector of log-moneyness query points.

- tau:

  Numeric vector of maturities (same length as `m`, OR a scalar when `m`
  is a vector for a single slice).

## Value

List with numeric vectors `w` (total variance) and `iv` (implied vol).
Length matches the longer of `m`, `tau`.
