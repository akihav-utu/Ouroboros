# Electric field at points

The electric field \\E = -\nabla V\\ at given points, either from a
mean-field object (central differences of
[`mep_points()`](https://akihav-utu.github.io/Ouroboros/reference/mep_points.md)
with step `h`), or from a potential on a grid (e.g.
[`mep_cube()`](https://akihav-utu.github.io/Ouroboros/reference/density_cube.md)):
central differences on the grid, then trilinear interpolation; the grid
must have orthogonal axes (as `cubegen` grids have). Close to nuclei the
potential has cusps; use points at least about 0.5 Angstrom away from
the atoms whose field is computed.

## Usage

``` r
electric_field(potential, points, h = 0.005)
```

## Arguments

- potential:

  A converged mean-field object, or an `ouroboros_cube` of the potential
  (Hartree per unit charge, Bohr grid).

- points:

  Data frame with `x`, `y`, `z` in Angstrom, e.g. from
  [`plane_points()`](https://akihav-utu.github.io/Ouroboros/reference/plane_points.md).

- h:

  Finite-difference step (Angstrom) with a mean-field object.

## Value

`points` with the columns `Ex`, `Ey`, `Ez` and `E` (magnitude) in atomic
units (1 a.u. = 51.42 V/Angstrom); `NA` outside a grid.
