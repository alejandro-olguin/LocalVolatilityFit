# Interpolate a flat knot vector onto the pricing grid

Convenience wrapper that reshapes a flat knot vector into a knot matrix
and interpolates it onto the dense pricing grid via
[`get_local_volatility()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_local_volatility.md).
This is the sigma-building step used inside the calibration loss
wrappers.

## Usage

``` r
get_sigma_interpolated(sigma_knots, knot_points_xy, knots_xy, grid_xy)
```

## Arguments

- sigma_knots:

  Flat numeric vector of knot-plane sigma values.

- knot_points_xy:

  List with integer fields `u_points` and `t_points`, as returned by
  [`get_knot_points_xy()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_knot_points_xy.md).

- knots_xy:

  List with numeric vectors `u` and `t`, as returned by
  [`get_knots_xy()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_knots_xy.md).

- grid_xy:

  Long-format pricing grid from
  [`get_grid_xy()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_grid_xy.md).

## Value

A numeric sigma matrix on the pricing grid (rows indexed by asset,
columns by time), clamped into `[1e-4, 100]`.

## See also

[`get_local_volatility()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_local_volatility.md),
[`get_grid_xy()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_grid_xy.md)
