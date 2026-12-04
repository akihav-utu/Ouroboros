# Density difference of a complex and its parts

`density_difference()` computes \\\Delta\rho = \rho\_{AB} - \rho_A -
\rho_B\\: how the electron density changes when the parts form the
complex, e.g. the hydrogen-bond density shift of a base pair.
`addDensityDifference()` draws it as two isosurfaces; by default red
where the complex has more electrons and blue where it has fewer.

## Usage

``` r
density_difference(
  mf,
  parts,
  dm = NULL,
  nx = 60,
  ny = 60,
  nz = 60,
  resolution = NULL,
  margin = 4
)

addDensityDifference(
  NGLVieweR,
  mf,
  parts,
  isolevel = 0.002,
  color = c("red", "blue"),
  opacity = 0.6,
  name = "density difference",
  nx = 60,
  ny = 60,
  nz = 60,
  resolution = NULL,
  margin = 4,
  digits = 5,
  param = list(),
  material = NULL,
  theme = NULL
)
```

## Arguments

- mf:

  Converged mean-field object of the complex.

- parts:

  List of converged mean-field objects of the parts.

- dm:

  Density matrix of the complex instead of `mf`'s.

- nx, ny, nz, resolution, margin:

  Grid, see
  [`cubegen_orbital()`](https://akihav-utu.github.io/Ouroboros/reference/cubegen_orbital.md).

- NGLVieweR:

  An NGLVieweR widget.

- isolevel:

  Value of the isosurfaces (+ and -), e/Bohr^3.

- color:

  Colours of the positive (density gained) and negative (density lost)
  surfaces.

- opacity, name, digits, param, material, theme:

  As in
  [`addCube()`](https://akihav-utu.github.io/Ouroboros/reference/addCube.md).

## Value

`density_difference()`: an `ouroboros_cube` (e/Bohr^3).

`addDensityDifference()`: the widget; the cube is in
`attr(widget, "density_difference")`.

## Details

The parts must have their atoms at the same positions as in the complex
and the same basis set on each atom. Each part's density matrix is
placed into the complex's basis (the part's basis functions are a subset
of the complex's), so \\\Delta\rho\\ is evaluated exactly, from one
density matrix, on the complex's grid. Parts computed in the full basis
of the complex (ghost atoms for the partner, counterpoise style) give
the counterpoise-corrected density difference. Needs 'RPySCF'.
