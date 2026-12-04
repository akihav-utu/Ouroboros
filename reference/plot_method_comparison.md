# Compare a property across methods

A dot (or bar) chart of one or more properties per method, optionally
coloured by a second variable (basis set, molecule, ...) and with
reference values (experiment, exact, a high-level method) drawn as
dashed lines. Several properties go into panels with their own y scales.

## Usage

``` r
plot_method_comparison(
  data,
  x = "method",
  y = "value",
  colour = NULL,
  panel = NULL,
  reference = NULL,
  type = c("point", "bar"),
  lines = NULL,
  colors = NULL,
  ylab = y,
  xlab = NULL,
  hover = NULL,
  digits = 6,
  ncol = NULL,
  scales = "free_y",
  point_size = 2.6,
  y_log = FALSE,
  x_angle = NULL,
  linetypes = NULL,
  x_log = FALSE,
  label = NULL,
  shape = NULL,
  marks = NULL,
  interactive = getOption("Ouroboros.interactive", FALSE)
)
```

## Arguments

- data:

  A data frame in long format, one row per value.

- x:

  Column for the x axis (usually the method). Its order of appearance is
  kept unless it is a factor; a numeric column (e.g. a bond length)
  gives a continuous axis, so the function also draws curves of a
  property against a parameter for several methods.

- y:

  Column with the values.

- colour:

  Optional column for colour (and lines joining the points of one
  colour).

- panel:

  Optional column for panels (`facet_wrap`, free y scales).

- reference:

  Reference value(s): a number, or a data frame with columns `value`,
  optionally `label` and the `panel` column (one line per panel).

- type:

  `"point"` or `"bar"`.

- lines:

  Join the points of one colour by lines (default: when `colour` is
  given and `type = "point"`). A character vector of `colour` values
  draws those series as lines without points and the others as points
  only (e.g. an exact curve and approximate values).

- colors:

  Optional named vector of colours for the `colour` values (or, without
  `colour`, for the `x` values).

- ylab, xlab:

  Axis titles.

- hover:

  Optional character vector of further columns shown in the hover text.

- digits:

  Significant digits in the hover text.

- ncol:

  Number of panel columns.

- scales:

  Panel scales for `facet_wrap()`: `"free_y"` (default), `"fixed"` (the
  same y range in all panels, for direct comparison), `"free_x"` or
  `"free"`.

- point_size:

  Size of the points (0 for lines only).

- y_log:

  Logarithmic y axis (for errors spanning several orders of magnitude);
  rows with values \<= 0 are dropped with a message.

- x_angle:

  Angle of the x tick labels in degrees. By default (`NULL`) category
  labels are turned by 45 degrees when they would crowd: when their
  characters, summed over the panels in a row, exceed about 40.

- linetypes:

  Optional named vector of line types (`"solid"`, `"dashed"`,
  `"dotted"`, ...) for the `colour` values, e.g. to tell a reference
  method or the unrestricted variant of a method apart.

- x_log:

  Logarithmic x axis (e.g. against the number of basis functions or the
  computation time); rows with x \<= 0 are dropped with a message.

- label:

  Optional column with a text label for each point (e.g. the basis set),
  drawn to the right of the point. Labels of points that lie close
  together are spread apart vertically so that they do not overlap.

- shape:

  Optional column for the point symbols (e.g. the basis set, when
  `colour` is the method).

- marks:

  Optional data frame of single points to mark (e.g. a minimum, or an
  experimental value) with columns `x`, `y`, `label` and, with `panel`,
  the panel column; drawn as black crosses.

- interactive:

  Return an interactive 'plotly' version with hover texts; default
  `getOption("Ouroboros.interactive", FALSE)`.

## Value

A ggplot object (or a plotly object with `interactive = TRUE`).

## Details

Reference lines are drawn dashed; a reference given as a data frame may
have a `linetype` column. When it has a `label` column, the label is
written above the line at its left end.

## See also

[`plot_scan()`](https://akihav-utu.github.io/Ouroboros/reference/plot_scan.md)
for potential energy curves,
[`plot_energy_decomposition()`](https://akihav-utu.github.io/Ouroboros/reference/plot_energy_decomposition.md).

## Examples

``` r
d <- data.frame(method = c("HF", "PBE", "B3LYP"),
                dipole_D = c(2.026, 1.869, 1.918))
if (requireNamespace("ggplot2", quietly = TRUE))
  plot_method_comparison(d, y = "dipole_D", reference = 1.855,
                         ylab = "dipole moment (D)")
```
