# Plot the exponents of a basis set

Draws each contracted function of a basis set as a row of dots, one dot
per primitive at its exponent (log scale), with the dot size giving the
weight \|c\| of the primitive and a line spanning the primitives of the
function. Tight functions (large exponents, near the nucleus) are on the
right, diffuse ones on the left. With several basis sets, each gets a
panel, so how the families are built can be compared at a glance.

## Usage

``` r
plot_basis_exponents(
  basis,
  element = NULL,
  ncol = 1,
  interactive = getOption("Ouroboros.interactive", FALSE)
)
```

## Arguments

- basis:

  One or more basis names known to PySCF, or a
  [`basis_table()`](https://akihav-utu.github.io/Ouroboros/reference/basis_table.md)
  data frame (which may hold several basis sets).

- element:

  Element symbol.

- ncol:

  Number of panel columns.

- interactive:

  Return an interactive 'plotly' version with hover texts; default
  `getOption("Ouroboros.interactive", FALSE)`.

## Value

A ggplot object (or a plotly object with `interactive = TRUE`).

## See also

[`basis_table()`](https://akihav-utu.github.io/Ouroboros/reference/basis_table.md),
[`basis_summary()`](https://akihav-utu.github.io/Ouroboros/reference/basis_summary.md).

## Examples

``` r
if (FALSE) { # \dontrun{
plot_basis_exponents(c("sto-3g", "6-31g*", "cc-pvdz", "aug-cc-pvdz"), "O")
} # }
```
