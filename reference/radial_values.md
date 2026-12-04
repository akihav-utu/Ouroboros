# Values of a radial function

Values of a radial function

## Usage

``` r
radial_values(f, r, primitives = FALSE)
```

## Arguments

- f:

  A
  [`sto_function()`](https://akihav-utu.github.io/Ouroboros/reference/sto_function.md)
  or
  [`gto_function()`](https://akihav-utu.github.io/Ouroboros/reference/sto_function.md)
  object.

- r:

  Distances from the nucleus (bohr).

- primitives:

  For a Gaussian, return a matrix with one column per weighted primitive
  (the columns sum to the function) instead.

## Value

Numeric vector \\R(r)\\ (or a matrix with `primitives = TRUE`).
