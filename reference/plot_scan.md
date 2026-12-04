# Potential energy curves of several methods

Plots energies against a coordinate (e.g. a bond length) for several
methods, with an optional second panel of the difference to a reference
method, labelled horizontal lines (e.g. the dissociation limit) and the
minimum of each curve. The data are a scan in wide form: one column for
the coordinate and one column of energies per method, as built by
[`rbind()`](https://rdrr.io/r/base/cbind.html) of one row per point.
Built on
[`plot_method_comparison()`](https://akihav-utu.github.io/Ouroboros/reference/plot_method_comparison.md).

## Usage

``` r
plot_scan(
  data,
  x = "R",
  methods = NULL,
  reference = NULL,
  limits = NULL,
  minima = FALSE,
  marks = NULL,
  range = NULL,
  difference_range = NULL,
  scale = 1000,
  unit = "mEh",
  colors = NULL,
  linetypes = NULL,
  xlab = x,
  ylab = "E (Eh)",
  point_size = 0,
  digits = 8,
  interactive = getOption("Ouroboros.interactive", FALSE)
)
```

## Arguments

- data:

  A data frame with the coordinate and one column per method.

- x:

  Column of the coordinate.

- methods:

  Columns to draw (default: every numeric column except `x`). A named
  vector renames them in the legend (names are the labels).

- reference:

  Optional method (one of `methods`) for a second panel with the
  difference E - E(reference) of every method.

- limits:

  Optional named numeric vector of horizontal lines in the energy panel,
  e.g. `c("2 E(H)" = 2 * E_H)`.

- minima:

  Mark the minimum of each curve (from
  [`diatomic_constants()`](https://akihav-utu.github.io/Ouroboros/reference/diatomic_constants.md));
  `TRUE` for all methods or a vector of methods.

- marks:

  Optional further points to mark in the energy panel: a data frame with
  `x`, `y` and `label` (e.g. a minimum found with
  [`optimize()`](https://rdrr.io/r/stats/optimize.html)).

- range, difference_range:

  Optional y ranges of the two panels; points outside are left out (a
  curve that leaves the range is cut).

- scale, unit:

  Factor and unit of the difference panel (default mEh).

- colors, linetypes:

  Optional named colours and line types per method.

- xlab, ylab:

  Axis title of the coordinate, and title of the energy panel.

- point_size:

  Size of the points (default 0, lines only).

- digits:

  Significant digits in the hover text.

- interactive:

  Return an interactive 'plotly' version with hover texts; default
  `getOption("Ouroboros.interactive", FALSE)`.

## Value

A ggplot object (or a plotly object with `interactive = TRUE`).

## See also

[`diatomic_constants()`](https://akihav-utu.github.io/Ouroboros/reference/diatomic_constants.md),
[`plot_method_comparison()`](https://akihav-utu.github.io/Ouroboros/reference/plot_method_comparison.md).

## Examples

``` r
R <- seq(0.5, 3, by = 0.1)
morse <- function(De, a, Re) De * (1 - exp(-a * (R - Re)))^2 - 1
scan <- data.frame(R = R, A = morse(0.17, 1.9, 0.74), B = morse(0.20, 1.7, 0.75))
if (requireNamespace("ggplot2", quietly = TRUE))
  plot_scan(scan, reference = "A", limits = c("dissociation" = -1 + 0.17),
            minima = TRUE, xlab = "R (Å)")
```
