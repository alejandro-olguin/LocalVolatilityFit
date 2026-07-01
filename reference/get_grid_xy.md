# Pricing-grid coordinates in long form

Pricing-grid coordinates in long form

## Usage

``` r
get_grid_xy(u_min, u_max, t_min, t_max, n_u, n_t)
```

## Arguments

- u_min, u_max:

  Asset bounds.

- t_min, t_max:

  Time bounds.

- n_u, n_t:

  Number of spatial / time intervals (grid has `n_u + 1` and `n_t + 1`
  nodes respectively).

## Value

A tibble with columns `u` and `t` over the Cartesian product of the two
axes. The raw axis vectors are also attached as `u_grid` and `t_grid`
attributes so downstream interpolators can skip re-deriving them.
