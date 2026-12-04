# Potential on the plane of a molecule

The molecular electrostatic potential on a grid of points in a plane (by
default the best plane of a planar molecule such as a base pair), from
[`mep_points()`](https://akihav-utu.github.io/Ouroboros/reference/mep_points.md).
The whole plane is computed, inside the molecule as well, so contours
and field lines are continuous; the map is cut at the edge of the grid
(`margin` or `extent`). Near a nucleus the potential rises towards the
nuclear value, so levels above a few hundred kcal/mol only draw small
circles around the atoms. `mask` sets the cores of chosen atoms to `NA`
if they should be left out. Use with
[`addContours()`](https://akihav-utu.github.io/Ouroboros/reference/addContours.md)
and
[`field_lines()`](https://akihav-utu.github.io/Ouroboros/reference/field_lines.md).

## Usage

``` r
mep_plane(
  mf,
  x,
  spacing = 0.15,
  margin = 3,
  atoms = NULL,
  mask = NULL,
  mask_scale = 0.8,
  extent = NULL
)
```

## Arguments

- mf:

  A converged mean-field object. A part of a complex computed with ghost
  atoms gives the potential of that part alone.

- x:

  The molecule that defines the plane (Angstrom).

- spacing, margin:

  Grid spacing and extent beyond the atoms (Angstrom).

- atoms:

  Atoms that define the plane (default all).

- mask:

  Atom numbers of `x` whose cores are set to `NA` (default none).

- mask_scale:

  Fraction of the van der Waals radius (Bondi) masked.

- extent:

  Half-widths of the box, see
  [`plane_points()`](https://akihav-utu.github.io/Ouroboros/reference/plane_points.md).

## Value

An `ouroboros_plane`: a list with the grid coordinates `u`, `v`
(Angstrom), the `value` matrix (length(u) x length(v), Hartree per unit
charge), and the plane's `centre`, `e1`, `e2`, `normal`.

## References

Bondi A (1964). van der Waals volumes and radii. J Phys Chem 68,
441-451. [doi:10.1021/j100785a001](https://doi.org/10.1021/j100785a001)
