# Calibrating Local-Volatility Surfaces with LocalVolatilityFit

## Overview

`LocalVolatilityFit` solves the **inverse problem** of local-volatility
(LV) modelling: given a set of observed option quotes, recover a smooth
two-dimensional surface $`\sigma_{\text{LV}}(K, \tau)`$ that reprices
the market. Pricing itself (1D/2D PDE, Heston, Monte Carlo) is delegated
to the companion
[`LocalVolatility`](https://github.com/alejandro-olguin/LocalVolatility)
package; this package layers calibration on top.

The package exposes several calibration routes behind a **common return
schema**, so they can be swapped without changing downstream code:

| Route | Function | Idea |
|----|----|----|
| Price-based | [`reconstruct_european_local_volatility()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_local_volatility.md) / [`reconstruct_american_local_volatility()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_american_local_volatility.md) | L-BFGS-B on a bicubic knot grid with Tikhonov smoothing |
| Parabolic + Dupire | [`reconstruct_european_lv_dupire()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_lv_dupire.md) | Parabolic-in-log-moneyness total-variance slices |
| SSVI + Dupire | [`reconstruct_european_lv_ssvi()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_lv_ssvi.md) | Three global SSVI parameters (Gatheral & Jacquier, 2014) |
| Spline + Dupire | [`reconstruct_european_lv_spline()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_lv_spline.md) | 2D tensor-product smoothing spline (Wood, 2017) |
| Andreasen-Huge | [`reconstruct_european_lv_andreasen_huge()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_lv_andreasen_huge.md) | Piecewise-linear per-maturity slices |

This vignette walks through the tidy input format, then calibrates the
same market with four of these routes and compares the resulting
surfaces.

``` r

library(LocalVolatilityFit)
```

## Tidy input format

Every calibration function consumes a **tidy** data frame of quotes,
following Wickham’s tidy-data standard: each row is one option quote (an
observation) and each column is one variable. The quote schema is
documented in `?\`lvfit-data\`\`; the columns used below are:

| Column | Meaning |
|----|----|
| `spot` | Underlying spot price |
| `k` | Strike |
| `tau` | Time to maturity (years) |
| `r_d` | Domestic / discount rate |
| `r_f` | Foreign / dividend rate (`q` for American) |
| `type` | `"call"` or `"put"` |
| `implied_volatility` | Black-Scholes implied vol of the quote |
| `price` | Option premium (required by the Andreasen-Huge route) |
| `w` | Per-quote calibration weight |

### Synthetic market

To keep the vignette self-contained we generate a smooth,
downward-skewed smile across five maturities. In practice you would
replace `make_quotes()` with your own market snapshot.

``` r

make_quotes <- function(spot = 100,
                        taus = c(0.08, 0.25, 0.5, 1.0, 1.5),
                        strikes = seq(70, 130, by = 2.5),
                        r_d = 0.03, r_f = 0.01,
                        atm_vol = 0.20, skew = -0.15, smile = 0.6) {
  rows <- lapply(taus, function(tau) {
    m  <- log(strikes / (spot * exp((r_d - r_f) * tau)))
    iv <- atm_vol + skew * m + smile * m^2
    d1 <- (log(spot / strikes) + (r_d - r_f + 0.5 * iv^2) * tau) /
      (iv * sqrt(tau))
    d2 <- d1 - iv * sqrt(tau)
    price <- spot * exp(-r_f * tau) * pnorm(d1) -
      strikes * exp(-r_d * tau) * pnorm(d2)
    data.frame(spot, k = strikes, tau, r_d, r_f, type = "call",
               implied_volatility = iv, price = price, w = 1)
  })
  do.call(rbind, rows)
}

quotes <- make_quotes()
head(quotes)
#>   spot    k  tau  r_d  r_f type implied_volatility    price w
#> 1  100 70.0 0.08 0.03 0.01 call          0.3307578 30.08795 1
#> 2  100 72.5 0.08 0.03 0.01 call          0.3111461 27.59404 1
#> 3  100 75.0 0.08 0.03 0.01 call          0.2936028 25.10026 1
#> 4  100 77.5 0.08 0.03 0.01 call          0.2779468 22.60682 1
#> 5  100 80.0 0.08 0.03 0.01 call          0.2640173 20.11426 1
#> 6  100 82.5 0.08 0.03 0.01 call          0.2516708 17.62410 1
```

``` r

taus <- sort(unique(quotes$tau))
cols <- hcl.colors(length(taus), "Zissou 1")
plot(NA, xlim = range(quotes$k), ylim = range(quotes$implied_volatility),
     xlab = "Strike", ylab = "Implied volatility", main = "Market smiles")
for (i in seq_along(taus)) {
  d <- quotes[quotes$tau == taus[i], ]
  lines(d$k, d$implied_volatility, col = cols[i], lwd = 2)
}
legend("topright", legend = sprintf("tau = %.2f", taus),
       col = cols, lwd = 2, bty = "n")
```

![Input implied-volatility smiles by
maturity.](local-volatility-calibration_files/figure-html/smile-plot-1.png)

Input implied-volatility smiles by maturity.

## The reconstruction grid

All routes evaluate the LV surface on a dense $`K \times \tau`$ grid,
described by the spatial domain (`u_min`, `u_max`, `n_u`) and the time
domain (`t_min`, `t_max`, `n_t`). A finer grid is smoother but slower.

``` r

dom <- list(u_min = 50, u_max = 200, t_min = 0, t_max = 1.5,
            n_u = 120, n_t = 120)
```

## Calibrating with the Dupire family

The smile-then-Dupire routes first fit a smooth implied-volatility
surface, then apply Dupire’s formula to obtain local volatility. They
are fast and require no PDE solves, so they run inline here.

``` r

fit_dupire <- reconstruct_european_lv_dupire(
  quotes, dom$u_min, dom$u_max, dom$t_min, dom$t_max, dom$n_u, dom$n_t)

fit_ssvi <- reconstruct_european_lv_ssvi(
  quotes, dom$u_min, dom$u_max, dom$t_min, dom$t_max, dom$n_u, dom$n_t)

fit_spline <- reconstruct_european_lv_spline(
  quotes, dom$u_min, dom$u_max, dom$t_min, dom$t_max, dom$n_u, dom$n_t,
  basis = "tp")

fit_ah <- reconstruct_european_lv_andreasen_huge(
  quotes, dom$u_min, dom$u_max, dom$t_min, dom$t_max, dom$n_u, dom$n_t)
```

### A common return schema

Each fit is a list with the same top-level fields, so downstream code is
route-agnostic:

``` r

str(fit_ssvi, max.level = 1, give.attr = FALSE)
#> List of 6
#>  $ lv_mat  : num [1:101, 1:80] 0.629 0.695 0.678 0.661 0.644 ...
#>  $ K_grid  : num [1:101] 70 70.6 71.2 71.8 72.4 73 73.6 74.2 74.8 75.4 ...
#>  $ tau_grid: num [1:80] 0.08 0.098 0.116 0.134 0.152 ...
#>  $ iv_rmse : num 0.00822
#>  $ method  : chr "SSVI + Dupire"
#>  $ params  :List of 4
```

- `lv_mat` — dense local-volatility matrix, indexed `[K, tau]`
- `K_grid`, `tau_grid` — the axes of `lv_mat`
- `iv_rmse` — in-sample implied-volatility root-mean-square error
- `method` — route label
- `params` — method-specific fitted parameters (e.g. SSVI’s `rho`,
  `eta`, `gamma`)

### Fit quality

``` r

fits <- list(`Parabolic + Dupire` = fit_dupire,
             `SSVI + Dupire`      = fit_ssvi,
             `Spline + Dupire`    = fit_spline,
             `Andreasen-Huge`     = fit_ah)

data.frame(
  method  = names(fits),
  iv_rmse = vapply(fits, function(f) f$iv_rmse, numeric(1)),
  row.names = NULL
)
#>               method     iv_rmse
#> 1 Parabolic + Dupire 0.002801516
#> 2      SSVI + Dupire 0.008217952
#> 3    Spline + Dupire 0.001976210
#> 4     Andreasen-Huge 0.002986564
```

### SSVI parameters

The SSVI route condenses the whole surface into three interpretable
global parameters plus an ATM total-variance term-structure.

``` r

fit_ssvi$params[c("rho", "eta", "gamma")]
#> $rho
#> [1] -0.3473708
#> 
#> $eta
#> [1] 7.088423
#> 
#> $gamma
#> [1] 0.01126758
```

## Visualising the surfaces

Because every route shares the `lv_mat` / `K_grid` / `tau_grid` schema,
a single helper plots any of them.

``` r

plot_surface <- function(fit, main) {
  image(x = fit$K_grid, y = fit$tau_grid, z = fit$lv_mat,
        col = hcl.colors(64, "YlOrRd", rev = TRUE),
        xlab = "Strike", ylab = "Maturity", main = main)
  contour(x = fit$K_grid, y = fit$tau_grid, z = fit$lv_mat,
          add = TRUE, col = "grey20")
}
```

``` r

op <- par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
plot_surface(fit_dupire, "Parabolic + Dupire")
plot_surface(fit_ssvi,   "SSVI + Dupire")
plot_surface(fit_spline, "Spline + Dupire")
plot_surface(fit_ah,     "Andreasen-Huge")
```

![Calibrated local-volatility surfaces from four
routes.](local-volatility-calibration_files/figure-html/surfaces-1.png)

Calibrated local-volatility surfaces from four routes.

``` r

par(op)
```

The routes agree on the broad shape — a downward skew that flattens with
maturity — but differ in smoothness. SSVI is the most parsimonious
(three parameters), the tensor-product spline is the most flexible, and
the parabolic and Andreasen-Huge routes sit in between.

## Price-based calibration (advanced)

The price-based routes calibrate the LV surface directly against option
premiums by minimising a weighted loss with a Tikhonov smoothness
penalty, using L-BFGS-B over a bicubic knot grid. Each objective
evaluation triggers a PDE solve, so these routes are considerably slower
and are therefore **not executed in this vignette**. The call pattern
is:

``` r

x_min <- min(quotes$k)
x_max <- max(quotes$k)

fit_pde <- reconstruct_european_local_volatility(
  quotes,
  initial_guess   = 0.20,
  u_min = x_min, u_max = x_max,
  t_min = 0,     t_max = max(quotes$tau),
  n_u = 200,     n_t = 350,
  tikhonov_weight = 100,
  maxit = 400
)
```

For American options, use
[`reconstruct_american_local_volatility()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_american_local_volatility.md)
with a `q` (dividend) column instead of `r_f`, and supply observed
`price` and `w` columns.

## Choosing a route

- **SSVI** — few parameters, guaranteed smooth, good default for a first
  pass.
- **Spline** — most flexible; tune the `basis` (`"cr"`, `"tp"`,
  `"tp_iso"`) and let `mgcv` pick smoothness by GCV.
- **Parabolic / Andreasen-Huge** — transparent per-maturity fits, useful
  when maturities are sparse.
- **Price-based L-BFGS-B** — most faithful to premiums (fits prices, not
  a smoothed IV surface), at a much higher computational cost. Prefer it
  for final production surfaces or American books.

## References

- Andreasen, J. & Huge, B. (2011). *Volatility Interpolation.* Risk.
- Dupire, B. (1994). *Pricing with a Smile.* Risk.
- Gatheral, J. & Jacquier, A. (2014). *Arbitrage-free SVI Volatility
  Surfaces.* Quantitative Finance.
- Wood, S. N. (2017). *Generalized Additive Models: An Introduction with
  R* (2nd ed.). Chapman & Hall/CRC.
- Olguín Astudillo, A. (2024). *A Two-Dimensional Local Volatility
  Approach to the Valuation of ADR Options.* Master’s thesis,
  Universidad Adolfo Ibáñez.
