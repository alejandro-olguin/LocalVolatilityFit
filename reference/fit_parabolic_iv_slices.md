# Fit parabolic (quadratic-in-log-moneyness) total-variance slices

Fits one \\w(m) = a + b\\m + c\\m^2\\ slice per unique maturity in
`data`, where total variance \\w = \sigma\_{IV}^2 \tau\\ and \\m =
\ln(K/F)\\ with forward \\F = S\exp((r_d - r_f)\tau)\\. Each slice is a
linear regression in closed form — no numerical optimisation, no initial
guess sensitivity.

## Usage

``` r
fit_parabolic_iv_slices(data)
```

## Arguments

- data:

  Tibble with columns `spot, k, tau, r_d, r_f, implied_volatility`.
  Maturities with fewer than 3 observations are dropped silently.

## Value

Tibble with one row per fitted maturity and columns
`tau, a, b, c, rss, n_obs`.
