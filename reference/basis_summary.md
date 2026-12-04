# Composition of a basis set

Summarises a basis set per element in the usual notation: the primitives
in parentheses and the contracted functions in brackets, e.g.
`(10s4p1d)/[3s2p1d]` for oxygen in cc-pVDZ, together with the number of
basis functions (spherical, 2l + 1 per shell).

## Usage

``` r
basis_summary(basis, elements)
```

## Arguments

- basis:

  One or more basis names known to PySCF.

- elements:

  Element symbols.

## Value

A data frame with columns `basis`, `element`, `primitives`,
`contracted`, `n_primitives` (distinct exponents per angular momentum,
counted with 2l + 1) and `n_functions`.

## See also

[`basis_table()`](https://akihav-utu.github.io/Ouroboros/reference/basis_table.md),
[`plot_basis_exponents()`](https://akihav-utu.github.io/Ouroboros/reference/plot_basis_exponents.md).

## Examples

``` r
if (FALSE) { # \dontrun{
basis_summary(c("sto-3g", "6-31g*", "cc-pvdz"), c("O", "H"))
} # }
```
