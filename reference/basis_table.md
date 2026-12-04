# Basis set as a table

Reads a basis set from PySCF's basis library (or a basis already in
PySCF's internal list format) and returns one row per primitive Gaussian
of each contracted function.

## Usage

``` r
basis_table(basis, element)
```

## Arguments

- basis:

  Basis name known to PySCF (e.g. `"sto-3g"`, `"6-31g*"`, `"cc-pvdz"`),
  or a basis in PySCF's format: a list of shells
  `list(l, c(exponent, coef1, coef2, ...), ...)`.

- element:

  Element symbol, e.g. `"O"`.

## Value

A data frame with columns `element`, `basis`, `func` (function label:
angular letter and running number within that angular momentum, e.g.
`"s1"`, `"s2"`, `"p1"`), `l`, `shell` (index of the contracted
function), `primitive`, `exponent` (bohr^-2) and `coefficient`.
Primitives with a zero coefficient in a general contraction are left
out.

## Details

A contracted Gaussian function is a fixed linear combination of
primitives, \\\chi(r) = \sum_i c_i N_i r^l e^{-\alpha_i r^2}\\, where
\\N_i\\ normalises primitive \\i\\. The coefficients \\c_i\\ are those
of the basis file and refer to normalised primitives, as in PySCF.
General contractions (several functions sharing one set of exponents, as
in the cc-pVXZ sets) give one function per coefficient column.

## See also

[`gto_function()`](https://akihav-utu.github.io/Ouroboros/reference/sto_function.md),
[`sto_fit()`](https://akihav-utu.github.io/Ouroboros/reference/sto_fit.md),
[`plot_radial_functions()`](https://akihav-utu.github.io/Ouroboros/reference/plot_radial_functions.md).

## Examples

``` r
if (FALSE) { # \dontrun{
basis_table("sto-3g", "O")
} # }
```
