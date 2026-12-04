# Plot a band structure (with the density of states)

Bands from
[`band_structure()`](https://akihav-utu.github.io/Ouroboros/reference/band_structure.md)
along the k-point path, with the special points marked; occupied and
empty bands in two colours and the reference energy (valence-band
maximum or Fermi level) as a dashed line. With `dos` (from
[`density_of_states()`](https://akihav-utu.github.io/Ouroboros/reference/density_of_states.md)),
the density of states is drawn at the right on the same energy axis.

## Usage

``` r
plot_band_structure(
  bands,
  dos = NULL,
  range = NULL,
  colors = c(occupied = "#2166AC", empty = "#B2182B"),
  compare = NULL,
  interactive = getOption("Ouroboros.interactive", FALSE)
)
```

## Arguments

- bands:

  A data frame from
  [`band_structure()`](https://akihav-utu.github.io/Ouroboros/reference/band_structure.md).

- dos:

  Optional data frame from
  [`density_of_states()`](https://akihav-utu.github.io/Ouroboros/reference/density_of_states.md).

- range:

  Energy range shown (eV); default from the lowest band to 6 eV above
  the reference.

- colors:

  Colours of the occupied and empty bands.

- compare:

  Optional bands to compare with (another method, or a model such as
  free-electron bands): a data frame with `distance`, `energy` (eV, on
  the same zero) and `band`, drawn as grey dashed lines.

- interactive:

  Return an interactive 'plotly' version; default
  `getOption("Ouroboros.interactive", FALSE)`.

## Value

A ggplot object (or a plotly object with `interactive = TRUE`).

## See also

[`band_structure()`](https://akihav-utu.github.io/Ouroboros/reference/band_structure.md),
[`plot_dos()`](https://akihav-utu.github.io/Ouroboros/reference/plot_dos.md).
