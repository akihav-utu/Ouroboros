# View the Brillouin zone with a k-point path

Draws the first Brillouin zone of a crystal
([`brillouin_zone()`](https://akihav-utu.github.io/Ouroboros/reference/brillouin_zone.md))
as a wire frame in an NGL viewer, with the k-point path of a band
structure
([`kpath()`](https://akihav-utu.github.io/Ouroboros/reference/kpath.md)),
its special points (labelled, with G as the Greek Gamma) and the
reciprocal lattice vectors as arrows. Distances are in 1/Angstrom.

## Usage

``` r
NGLVieweR_brillouin_zone(
  x,
  path = NULL,
  reciprocal = TRUE,
  colors = c(edges = "#555555", path = "#B2182B", points = "#B2182B", reciprocal =
    "#2166AC"),
  fill = getOption("Ouroboros.fill", 0.9),
  width = NULL,
  height = NULL
)
```

## Arguments

- x:

  A crystal (an `ouroboros_molecule` with a `cell` attribute).

- path:

  A k-point path from
  [`kpath()`](https://akihav-utu.github.io/Ouroboros/reference/kpath.md);
  default the standard path of the lattice. `NULL` paths are recognised
  for fcc, bcc, simple cubic and hexagonal lattices; `FALSE` draws no
  path.

- reciprocal:

  Draw the reciprocal lattice vectors b1, b2, b3.

- colors:

  Colours of the zone edges, the path, the special points and the
  reciprocal vectors.

- fill:

  Fraction of the viewer filled by the zone.

- width, height:

  Widget size (CSS).

## Value

An NGLVieweR widget.

## See also

[`brillouin_zone()`](https://akihav-utu.github.io/Ouroboros/reference/brillouin_zone.md),
[`kpath()`](https://akihav-utu.github.io/Ouroboros/reference/kpath.md),
[`plot_band_structure()`](https://akihav-utu.github.io/Ouroboros/reference/plot_band_structure.md).

## Examples

``` r
if (FALSE) { # \dontrun{
f <- system.file("extdata", "cod", "9011998.cif", package = "Ouroboros")
NGLVieweR_brillouin_zone(primitive_cell(read_cif(f, expand = "cell")))
} # }
```
