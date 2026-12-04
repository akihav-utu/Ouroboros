# Slater and Gaussian radial functions

Build normalised radial functions for plots and comparisons.
`sto_function()` is a Slater-type function \\R(r) = N r^{n-1} e^{-\zeta
r}\\; `gto_function()` is a contracted Gaussian \\R(r) = N \sum_i c_i
N_i r^l e^{-\alpha_i r^2}\\, normalised as a whole (as PySCF does).
Evaluate them with
[`radial_values()`](https://akihav-utu.github.io/Ouroboros/reference/radial_values.md).

## Usage

``` r
sto_function(zeta, n = 1, l = n - 1, name = NULL)

gto_function(exponent, coefficient = 1, l = 0, func = NULL, name = NULL)
```

## Arguments

- zeta:

  Slater exponent (bohr^-1).

- n:

  Principal quantum number of the Slater function (power \\r^{n-1}\\).

- l:

  Angular momentum (for a Slater function it only labels the function;
  for a Gaussian it gives the power \\r^l\\).

- name:

  Optional display name.

- exponent:

  Gaussian exponents (bohr^-2), or a
  [`basis_table()`](https://akihav-utu.github.io/Ouroboros/reference/basis_table.md)
  data frame (then `func` picks the function, and `l` comes from the
  table).

- coefficient:

  Contraction coefficients of normalised primitives.

- func:

  With a
  [`basis_table()`](https://akihav-utu.github.io/Ouroboros/reference/basis_table.md)
  data frame: the function label, e.g. `"s2"`; may be omitted when the
  table holds one function.

## Value

An object of class `radial_function`.

## Examples

``` r
s <- sto_function(1)
g <- gto_function(c(3.42525091, 0.62391373, 0.16885540) / 1.24^2,
                  c(0.15432897, 0.53532814, 0.44463454))
radial_values(s, 0:3)
#> [1] 2.00000000 0.73575888 0.27067057 0.09957414
radial_values(g, 0:3)
#> [1] 1.6128826 0.7269108 0.2738729 0.0975970
```
