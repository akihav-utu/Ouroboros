# Plot an equation of state

The energies of
[`eos_fit()`](https://akihav-utu.github.io/Ouroboros/reference/eos_fit.md)
(points) and the fitted Birch-Murnaghan curve, relative to the minimum,
in meV per atom, against the volume per atom or (with `lattice`) a
lattice constant. The minimum is marked dashed, an experimental value
(`reference`) dotted.

## Usage

``` r
plot_eos(
  fit,
  lattice = NULL,
  reference = NULL,
  color = "#2166AC",
  interactive = getOption("Ouroboros.interactive", FALSE)
)
```

## Arguments

- fit:

  An `ouroboros_eos` from
  [`eos_fit()`](https://akihav-utu.github.io/Ouroboros/reference/eos_fit.md).

- lattice:

  Optional function turning the volume per cell into a lattice constant
  for the x axis, e.g. `function(V) (4 * V)^(1/3)` for the primitive
  cell of an fcc lattice (the edge of the conventional cube).

- reference:

  Optional experimental value on the x axis (volume per atom, or the
  lattice constant with `lattice`).

- color:

  Colour of the points and the curve.

- interactive:

  Return an interactive 'plotly' version; default
  `getOption("Ouroboros.interactive", FALSE)`.

## Value

A ggplot object (or a plotly object with `interactive = TRUE`).

## See also

[`eos_fit()`](https://akihav-utu.github.io/Ouroboros/reference/eos_fit.md).
