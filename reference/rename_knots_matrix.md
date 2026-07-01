# Label the rows and columns of a knot matrix

Attaches the asset-knot coordinates as row names and the maturity-knot
coordinates as column names, purely to aid inspection and plotting of a
fitted knot surface.

## Usage

``` r
rename_knots_matrix(knots_z_matrix, knots_xy)
```

## Arguments

- knots_z_matrix:

  Numeric knot matrix (u x t), e.g. from
  [`get_knots_z_as_matrix()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_knots_z_as_matrix.md).

- knots_xy:

  List with numeric vectors `u` (spatial knots) and `t` (time knots), as
  returned by
  [`get_knots_xy()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_knots_xy.md).

## Value

The input matrix with `rownames` set to `knots_xy$u` and `colnames` set
to `knots_xy$t`.

## See also

[`get_knots_xy()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_knots_xy.md),
[`get_knots_z_as_matrix()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_knots_z_as_matrix.md)
