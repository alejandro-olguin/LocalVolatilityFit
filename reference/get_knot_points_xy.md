# Derive knot grid dimensions from observation count and maturities

Derive knot grid dimensions from observation count and maturities

## Usage

``` r
get_knot_points_xy(n_obs, tau)
```

## Arguments

- n_obs:

  Number of observations in the calibration set.

- tau:

  Vector of unique maturities (any order).

## Value

A list with integer fields `u_points` and `t_points`.
