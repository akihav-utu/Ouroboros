# Colour domain for a potential on a density surface

Colour domain for a potential on a density surface

## Usage

``` r
mep_domain(density, potential, isolevel = 0.002, probs = 0.98)
```

## Arguments

- density, potential:

  `ouroboros_cube`s on the same grid.

- isolevel:

  Density of the surface.

- probs:

  Quantile of `|potential|` near the surface.

## Value

`c(-m, m)`.
