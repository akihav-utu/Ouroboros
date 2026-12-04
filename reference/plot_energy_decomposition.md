# Plot the energy terms of several methods

Grouped bars of the terms of
[`energy_decomposition()`](https://akihav-utu.github.io/Ouroboros/reference/energy_decomposition.md).
With a reference method (by default the first row, e.g. HF) the bars are
the changes of each term relative to it, which shows where the methods
differ: the large terms \\T\\, \\V\_{ne}\\ and \\J\\ nearly cancel and
the difference comes from exchange and correlation.

## Usage

``` r
plot_energy_decomposition(
  x,
  reference = 1L,
  split_xc = FALSE,
  unit = c("mEh", "Eh"),
  colors = NULL,
  interactive = getOption("Ouroboros.interactive", FALSE)
)
```

## Arguments

- x:

  An
  [`energy_decomposition()`](https://akihav-utu.github.io/Ouroboros/reference/energy_decomposition.md)
  data frame, or what it accepts.

- reference:

  Row (number or method name) to subtract, or `NULL` for the absolute
  terms.

- split_xc:

  Show exchange and correlation as separate bars instead of their sum.

- unit:

  `"mEh"` or `"Eh"`.

- colors:

  Optional named vector of colours per method.

- interactive:

  Return an interactive 'plotly' version with hover texts; default
  `getOption("Ouroboros.interactive", FALSE)`.

## Value

A ggplot object (or a plotly object with `interactive = TRUE`).

## See also

[`energy_decomposition()`](https://akihav-utu.github.io/Ouroboros/reference/energy_decomposition.md),
[`plot_method_comparison()`](https://akihav-utu.github.io/Ouroboros/reference/plot_method_comparison.md).

## Examples

``` r
terms <- data.frame(method = c("HF", "PBE"), T = c(76.0036, 76.0271),
  V_ne = c(-199.1133, -199.1394), J = c(46.8215, 46.8069),
  E_x_HF = c(-8.9584, 0), E_x_DFT = c(0, -8.9301), E_c = c(0, -0.3269),
  E_xc = c(-8.9584, -9.2570), E_nuc = 9.1895, E_total = c(-76.0571, -76.3728))
if (requireNamespace("ggplot2", quietly = TRUE)) plot_energy_decomposition(terms)
```
