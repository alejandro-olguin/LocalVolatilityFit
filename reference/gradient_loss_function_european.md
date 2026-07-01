# Central-difference gradient of the European loss

See
[`gradient_loss_function_american`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/gradient_loss_function_american.md)
for parallelisation notes.

## Usage

``` r
gradient_loss_function_european(
  sigma_knots,
  data,
  knot_points_xy,
  knots_xy,
  grid_xy,
  u_min,
  u_max,
  n_u,
  n_t,
  tikhonov_weight,
  anchor_weight = 0,
  sigma_anchor = NULL,
  h = 1e-05,
  mc.cores = 1L
)
```

## Arguments

- sigma_knots:

  Flat vector of knot-plane sigma values.

- data:

  Data frame with columns `price, w, spot, k, tau, r_d, r_f, type`.

- knot_points_xy, knots_xy, grid_xy:

  Outputs of
  [`get_knot_points_xy`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_knot_points_xy.md),
  [`get_knots_xy`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_knots_xy.md),
  [`get_grid_xy`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_grid_xy.md).

- u_min, u_max, n_u, n_t:

  Pricing grid geometry.

- tikhonov_weight:

  Roughness penalty weight (\>= 0).

- anchor_weight, sigma_anchor:

  Optional mean-squared penalty pulling the current sigma toward
  `sigma_anchor`. Both must be supplied to activate.

- h:

  Relative finite-difference step.

- mc.cores:

  Number of parallel worker processes. Defaults to 1 (serial).

## Value

Numeric vector, same length as `sigma_knots`.
