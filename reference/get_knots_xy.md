# Build knot coordinates on the asset / time axes

Build knot coordinates on the asset / time axes

## Usage

``` r
get_knots_xy(n_obs, tau, u_min, u_max)
```

## Arguments

- n_obs:

  Number of observations.

- tau:

  Maturities (years).

- u_min, u_max:

  Asset-grid bounds.

## Value

A list with numeric vectors `u` (spatial knots) and `t` (time knots).
