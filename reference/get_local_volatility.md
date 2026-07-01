# Interpolate a knot surface onto a dense pricing grid

Uses bicubic interpolation and clamps sigma into `[1e-4, 100]` for
downstream PDE stability. Query points outside the knot domain are
flat-extrapolated (query coords are clamped to the knot range before
calling [`akima::bicubic`](https://rdrr.io/pkg/akima/man/bicubic.html),
so the boundary knot values are used instead of a spline extrapolation
that may over/undershoot wildly).

## Usage

``` r
get_local_volatility(knots_z, knots_xy, grid_xy)
```

## Arguments

- knots_z:

  Knot matrix (u x t).

- knots_xy:

  List with `u` and `t` coordinate vectors.

- grid_xy:

  Long-format data frame / tibble with columns `u` and `t` for the
  pricing grid (as returned by
  [`get_grid_xy`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_grid_xy.md)).

## Value

A numeric matrix of sigma values, rows indexed by u, columns by t.
