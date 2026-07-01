# American LV calibration loss (R wrapper)

Interpolates a flat knot vector onto the pricing grid and delegates to
the C++
[`calculate_loss_american`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/calculate_loss_american.md).
Supports an optional anchor-to-prior penalty to stabilise the optimiser
around an initial guess.

## Usage

``` r
loss_function_american(
  sigma_knots,
  data,
  knot_points_xy,
  knots_xy,
  grid_xy,
  u_min,
  u_max,
  n_u,
  n_t,
  lambda,
  tolerance,
  tikhonov_weight,
  anchor_weight = 0,
  sigma_anchor = NULL
)
```

## Arguments

- sigma_knots:

  Flat vector of knot-plane sigma values.

- data:

  Data frame with columns `price, w, spot, k, tau, r_d, q, type`.

- knot_points_xy, knots_xy, grid_xy:

  Outputs of
  [`get_knot_points_xy`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_knot_points_xy.md),
  [`get_knots_xy`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_knots_xy.md),
  [`get_grid_xy`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_grid_xy.md).

- u_min, u_max, n_u, n_t:

  Pricing grid geometry.

- lambda, tolerance:

  American penalty-iteration controls.

- tikhonov_weight:

  Roughness penalty weight (\>= 0).

- anchor_weight, sigma_anchor:

  Optional mean-squared penalty pulling the current sigma toward
  `sigma_anchor`. Both must be supplied to activate.

## Value

Scalar loss.
