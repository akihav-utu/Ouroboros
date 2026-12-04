# Plot radial functions

Draws Slater and Gaussian radial functions with 'ggplot2', for example a
Slater function and its STO-nG fits. Three quantities can be shown: the
radial function \\R(r)\\, the radial probability density \\r^2 R(r)^2\\,
or the difference from a reference function.

## Usage

``` r
plot_radial_functions(
  functions,
  quantity = c("radial", "density", "difference"),
  reference = 1,
  range = NULL,
  log = FALSE,
  primitives = FALSE,
  unit = c("bohr", "angstrom"),
  n = 500,
  colors = NULL,
  interactive = getOption("Ouroboros.interactive", FALSE)
)
```

## Arguments

- functions:

  A named list of
  [`sto_function()`](https://akihav-utu.github.io/Ouroboros/reference/sto_function.md)
  /
  [`gto_function()`](https://akihav-utu.github.io/Ouroboros/reference/sto_function.md)
  objects (names are used in the legend), a single one, or an
  [`sto_fit()`](https://akihav-utu.github.io/Ouroboros/reference/sto_fit.md)
  result (the Slater function and its fit), or a list of
  [`sto_fit()`](https://akihav-utu.github.io/Ouroboros/reference/sto_fit.md)
  results (one Slater function, several fits).

- quantity:

  `"radial"` (\\R\\), `"density"` (\\r^2R^2\\) or `"difference"` (\\R -
  R\_{ref}\\).

- reference:

  Name (or index) of the reference for `"difference"`; default the first
  function.

- range:

  Range of r (in `unit`); default from 0 to where all densities have
  died off.

- log:

  Logarithmic y axis (positive values only), e.g. to see the tails.

- primitives:

  Also draw the weighted primitives of the Gaussian functions (thin
  dashed lines), which sum to the function.

- unit:

  `"bohr"` or `"angstrom"` for the r axis. Function values are always in
  atomic units (bohr^-3/2).

- n:

  Number of points.

- colors:

  Optional colours, one per function.

- interactive:

  Return an interactive 'plotly' version with hover texts; default
  `getOption("Ouroboros.interactive", FALSE)`.

## Value

A ggplot object (or a plotly object with `interactive = TRUE`).

## Examples

``` r
fits <- list(sto_fit(1), sto_fit(3))
if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_radial_functions(fits)
  plot_radial_functions(fits, quantity = "difference")
}
```
