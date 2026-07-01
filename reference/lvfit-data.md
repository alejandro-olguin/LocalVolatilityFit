# Tidy option-quote data for local-volatility calibration

Every calibration and reconstruction entry point in LocalVolatilityFit
consumes a single *tidy* data frame of option quotes, following
Wickham's tidy-data standard: each row is one observation (a single
option quote) and each column is one variable. No column encodes more
than one variable, and no variable is spread across multiple columns.

## Columns

The full vocabulary of recognised variables is below. Individual routes
use the subset they need (see each function's own `@param data`);
supplying extra columns is harmless.

- `spot`:

  Underlying spot price \\S\\ (numeric, \> 0).

- `k`:

  Strike price \\K\\ (numeric, \> 0).

- `tau`:

  Time to expiry in years \\\tau\\ (numeric, \> 0).

- `r_d`:

  Domestic / discount risk-free rate (numeric, continuously compounded).

- `r_f`:

  Foreign rate or continuous dividend / cost-of-carry yield (numeric).
  Named `q` in the American price-space routes, where it plays the same
  cost-of-carry role.

- `type`:

  Option type, `"call"` or `"put"` (character).

- `implied_volatility`:

  Black-Scholes implied volatility (numeric, \> 0). Required by the
  implied-vol / Dupire routes.

- `price`:

  Observed option price (numeric, \> 0). Required by the price-space
  routes (American calibration, Andreasen-Huge).

- `w`:

  Non-negative observation weight used in the calibration loss (numeric,
  \>= 0). Rows with `w == 0` are skipped.

## Tidy-data expectations

- One option quote per row; never aggregate multiple quotes into a
  single cell.

- One variable per column; keep `k`, `tau`, and rates in separate
  columns rather than encoding them in a composite key.

- Maturities need not be regularly spaced, and strikes need not be
  shared across maturities. Routes that fit per-maturity slices simply
  [`split()`](https://rdrr.io/r/base/split.html) on the `tau` column.
