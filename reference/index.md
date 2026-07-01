# Package index

## European calibration

Reconstruct European local-volatility surfaces.

- [`reconstruct_european_local_volatility()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_local_volatility.md)
  : Reconstruct a European local-volatility surface from market prices
- [`reconstruct_european_lv_dupire()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_lv_dupire.md)
  : Reconstruct a European local-volatility surface via SVI-adjacent
  Dupire
- [`reconstruct_european_lv_ssvi()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_lv_ssvi.md)
  : Reconstruct a European LV surface via SSVI + Dupire
- [`reconstruct_european_lv_spline()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_lv_spline.md)
  : Reconstruct a European LV via 2D smoothing spline + Dupire
- [`reconstruct_european_lv_andreasen_huge()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_lv_andreasen_huge.md)
  : Reconstruct a European LV via Andreasen-Huge one-step interpolation

## American calibration

- [`reconstruct_american_local_volatility()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_american_local_volatility.md)
  : Reconstruct an American local-volatility surface from market prices

## Smile fitting

Implied-volatility slice fits used by the Dupire family.

- [`fit_parabolic_iv_slices()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/fit_parabolic_iv_slices.md)
  : Fit parabolic (quadratic-in-log-moneyness) total-variance slices
- [`eval_parabolic_iv()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/eval_parabolic_iv.md)
  : Evaluate a parabolic-slice total-variance / IV surface

## Loss functions and gradients

- [`loss_function_american()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/loss_function_american.md)
  : American LV calibration loss (R wrapper)
- [`loss_function_european()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/loss_function_european.md)
  : European LV calibration loss (R wrapper)
- [`calculate_loss_american()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/calculate_loss_american.md)
  : Calibration loss for American local-volatility surfaces
  (price-space)
- [`calculate_loss_european()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/calculate_loss_european.md)
  : Calibration loss for European local-volatility surfaces (IV-space)
- [`gradient_loss_function_american()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/gradient_loss_function_american.md)
  : Central-difference gradient of the American loss
- [`gradient_loss_function_european()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/gradient_loss_function_european.md)
  : Central-difference gradient of the European loss

## Grid and knot helpers

Build the reconstruction grid and interpolate the surface.

- [`get_knots_xy()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_knots_xy.md)
  : Build knot coordinates on the asset / time axes
- [`get_knot_points_xy()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_knot_points_xy.md)
  : Derive knot grid dimensions from observation count and maturities
- [`get_grid_xy()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_grid_xy.md)
  : Pricing-grid coordinates in long form
- [`get_knots_z_as_matrix()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_knots_z_as_matrix.md)
  : Reshape a flat knot vector into a u x t matrix
- [`rename_knots_matrix()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/rename_knots_matrix.md)
  : Label the rows and columns of a knot matrix
- [`get_local_volatility()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_local_volatility.md)
  : Interpolate a knot surface onto a dense pricing grid
- [`get_sigma_interpolated()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/get_sigma_interpolated.md)
  : Interpolate a flat knot vector onto the pricing grid

## Data format

- [`lvfit-data`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/lvfit-data.md)
  : Tidy option-quote data for local-volatility calibration
- [`LocalVolatilityFit`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/LocalVolatilityFit-package.md)
  [`LocalVolatilityFit-package`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/LocalVolatilityFit-package.md)
  : LocalVolatilityFit: Calibration Framework for Local Volatility
  Models
