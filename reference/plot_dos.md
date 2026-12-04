# Plot a density of states

One density of states from
[`density_of_states()`](https://akihav-utu.github.io/Ouroboros/reference/density_of_states.md),
with the occupied part filled, or several (a named list) as lines on one
energy axis, e.g. a crystal with and without dopants. A projected DOS
(column `projected`) is drawn as a filled area in the colour of its
curve. A Fermi level (attribute `fermi`) is marked by a dotted line.

## Usage

``` r
plot_dos(
  dos,
  range = NULL,
  per_atom = FALSE,
  fill = "#9ECAE1",
  colors = c("grey20", "#2166AC", "#B2182B", "#1B7837", "#E08214"),
  interactive = getOption("Ouroboros.interactive", FALSE)
)
```

## Arguments

- dos:

  A data frame from
  [`density_of_states()`](https://akihav-utu.github.io/Ouroboros/reference/density_of_states.md),
  or a named list of them.

- range:

  Energy range (eV); default all.

- per_atom:

  Divide by the number of atoms in the cell (to compare cells of
  different size).

- fill:

  Colour of the filled (occupied) part of a single DOS.

- colors:

  Colours of the curves of a list (recycled).

- interactive:

  Return an interactive 'plotly' version; default
  `getOption("Ouroboros.interactive", FALSE)`.

## Value

A ggplot object (or a plotly object with `interactive = TRUE`).

## See also

[`density_of_states()`](https://akihav-utu.github.io/Ouroboros/reference/density_of_states.md),
[`plot_band_structure()`](https://akihav-utu.github.io/Ouroboros/reference/plot_band_structure.md).
