# Points on the plane of a molecule

A regular grid of points on the best plane (least squares) through the
atoms of a planar molecule such as a base pair, e.g. for
[`electric_field()`](https://akihav-utu.github.io/Ouroboros/reference/electric_field.md).

## Usage

``` r
plane_points(
  x,
  spacing = 0.5,
  margin = 2,
  atoms = NULL,
  offset = 0,
  extent = NULL
)
```

## Arguments

- x:

  A molecule.

- spacing:

  Grid spacing (Angstrom).

- margin:

  Extent beyond the atoms (Angstrom).

- atoms:

  Atom numbers that define the plane (default all).

- offset:

  Shift of the plane along its normal (Angstrom).

- extent:

  Instead of `margin`: half-widths of a box centred on the atoms,
  `c(along e1, along e2)` or one number for both (Angstrom).

## Value

A data frame with `x`, `y`, `z` (Angstrom), the in-plane coordinates
`u`, `v`, and the distance `d_atom` to the nearest atom. The plane's
centre, axes and normal are in `attr(, "plane")`.
