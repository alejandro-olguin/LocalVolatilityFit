# Reshape a flat knot vector into a u x t matrix

Reshapes the flat knot vector optimised by the L-BFGS-B drivers back
into a `u_points` x `t_points` matrix, with the spatial (asset) axis
varying down the rows and the time axis across the columns.

## Usage

``` r
get_knots_z_as_matrix(knots_z, knot_points_xy)
```

## Arguments

- knots_z:

  Flat numeric vector of knot-plane sigma values, laid out in
  column-major order (spatial axis fastest).

- knot_points_xy:

  List with integer fields `u_points` and `t_points`, as returned by
  [`get_knot_points_xy()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_knot_points_xy.md).

## Value

A numeric matrix with `u_points` rows and `t_points` columns.

## See also

[`get_knot_points_xy()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_knot_points_xy.md),
[`rename_knots_matrix()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/rename_knots_matrix.md)
