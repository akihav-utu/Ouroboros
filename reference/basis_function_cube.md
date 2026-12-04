# A single basis function on a grid

`basis_function_cube()` evaluates one atomic basis function of a PySCF
molecule on a grid (via
[`orbital_cube()`](https://akihav-utu.github.io/Ouroboros/reference/orbital_cube.md)
with a unit coefficient vector); `addBasisFunction()` adds it to a
viewer as positive and negative isosurfaces, like
[`addOrbital()`](https://akihav-utu.github.io/Ouroboros/reference/addOrbital.md).
This shows what the basis set offers: a tight core s function, the inner
and outer parts of a split valence shell, a d polarisation function on
oxygen, or a diffuse s function.

## Usage

``` r
basis_function_cube(
  mol,
  ao,
  nx = 60,
  ny = 60,
  nz = 60,
  resolution = NULL,
  margin = 5
)

addBasisFunction(
  NGLVieweR,
  mol,
  ao,
  isolevel = 0.05,
  color = c("blue", "red"),
  opacity = 0.6,
  name = NULL,
  nx = 60,
  ny = 60,
  nz = 60,
  resolution = NULL,
  margin = 5,
  digits = 4,
  param = list(),
  material = NULL,
  theme = NULL
)
```

## Arguments

- mol:

  A PySCF `Mole` (or a mean-field object, whose `mol` is used).

- ao:

  The basis function: an R index (1-based) or a label as in
  `mol$ao_labels()`, e.g. `"0 O 3dz^2"` (atoms counted from 0 as in
  PySCF; spaces at the ends are ignored).

- nx, ny, nz, resolution, margin:

  Grid, see
  [`cubegen_orbital()`](https://akihav-utu.github.io/Ouroboros/reference/cubegen_orbital.md).

- NGLVieweR:

  An NGLVieweR widget.

- isolevel:

  Isosurface value;
  [`addDensity()`](https://akihav-utu.github.io/Ouroboros/reference/addOrbital.md)
  defaults to 0.02 for the total and 0.005 for the spin density.

- color, opacity, name, param, material, theme:

  See
  [`addCube()`](https://akihav-utu.github.io/Ouroboros/reference/addCube.md);
  `name` defaults to the orbital name (e.g. `"HOMO"`) or `"density"`.

- digits:

  Significant digits of the grid values sent to the viewer.

## Value

An `ouroboros_cube`, or the widget.

## Examples

``` r
if (FALSE) { # \dontrun{
library(RPySCF)
mol <- gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
             basis = "6-31g*", verbose = 0)
NGLVieweR_mole(mol) |> addBasisFunction(mol, "0 O 3dz^2", isolevel = 0.1)
} # }
```
