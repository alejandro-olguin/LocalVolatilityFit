# Changelog

## LocalVolatilityFit 0.1.0

### Bug fixes

- [`reconstruct_american_local_volatility()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_american_local_volatility.md)
  and
  [`reconstruct_european_local_volatility()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_local_volatility.md)
  no longer fail on small calibration sets. The spatial knot count is
  now floored at 2 so the knot matrix and the asset axis stay
  dimensionally consistent (previously
  [`akima::bicubic()`](https://rdrr.io/pkg/akima/man/bicubic.html)
  aborted with “dim(z)\[1\] and length of x differs!” when
  `floor(n_obs / n_maturities) <= 1`).

- [`fit_parabolic_iv_slices()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/fit_parabolic_iv_slices.md)
  now returns a zero-row tibble (rather than `NULL`) when no maturity
  has at least three strikes, so
  [`reconstruct_european_lv_dupire()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_lv_dupire.md)
  reports the intended “need \>= 2 maturities” error instead of a
  cryptic “argument is of length zero”.

- [`reconstruct_european_lv_andreasen_huge()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/reconstruct_european_lv_andreasen_huge.md)
  now validates that a `price` column is present and errors clearly when
  only `implied_volatility` is supplied. Previously a missing `price`
  column silently produced a flat, data-independent surface (the
  per-slice optimiser was a no-op).

### Documentation

- Every exported function now has complete roxygen documentation
  (`@param`/`@return`), and all internal helpers are documented with
  `@noRd`.
- Added a package-level overview and a shared `lvfit-data` topic
  documenting the tidy option-quote schema consumed by every calibration
  entry point.

### Internal

- Removed a duplicated internal `.bs_call()` definition; a single
  shared, division-by-zero-guarded implementation is now used
  throughout.
- `DESCRIPTION` now declares `tibble`, `mgcv`, `parallel`, and `stats`
  under `Imports` and drops the unused `reshape2` and `purrr`.
- [`calculate_loss_american()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/calculate_loss_american.md)
  and
  [`calculate_loss_european()`](https://alejandro-olguin.github.io/LocalVolatilityFit/reference/calculate_loss_european.md)
  now call `LocalVolatility` through its exported R API
  (`batch_price_*`) instead of relying on non-exported C++ symbols,
  restoring compatibility with `LocalVolatility` 3.2.0.
- Added a `testthat` suite covering the fixes above.
