# Add a molecular orbital or a density

`addOrbital()` computes one orbital on a grid with
`pyscf.tools.cubegen.orbital`
([`cubegen_orbital()`](https://akihav-utu.github.io/Ouroboros/reference/cubegen_orbital.md))
and adds it as positive and negative isosurfaces
([`addCube()`](https://akihav-utu.github.io/Ouroboros/reference/addCube.md)).
`addDensity()` does the same for the total or spin density with
`cubegen.density`. Both need 'RPySCF'.

## Usage

``` r
addOrbital(
  NGLVieweR,
  mf,
  orbital = "HOMO",
  spin = c("alpha", "beta"),
  mo_coeff = NULL,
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

addDensity(
  NGLVieweR,
  mf,
  dm = NULL,
  type = c("total", "spin"),
  isolevel = NULL,
  color = c("blue", "red"),
  opacity = 0.6,
  name = "density",
  nx = 60,
  ny = 60,
  nz = 60,
  resolution = NULL,
  margin = 4,
  digits = 4,
  param = list(),
  material = NULL,
  theme = NULL
)
```

## Arguments

- NGLVieweR:

  An NGLVieweR widget.

- mf:

  A converged PySCF mean-field object
  ([`scf_RHF()`](https://rdrr.io/pkg/RPySCF/man/scf_RHF.html),
  [`dft_UKS()`](https://rdrr.io/pkg/RPySCF/man/dft_UKS.html), ...), the
  result of
  [`molden_load()`](https://akihav-utu.github.io/Ouroboros/reference/molden_load.md),
  or a `Mole` together with `mo_coeff` (or `dm`).

- orbital:

  An orbital name (`"HOMO"`, `"LUMO+1"`, ...; see
  [`orbital_index()`](https://akihav-utu.github.io/Ouroboros/reference/orbital_index.md))
  or an R column number of `mo_coeff`.

- spin:

  `"alpha"` or `"beta"` orbitals of unrestricted results.

- mo_coeff:

  Orbital coefficients to use instead of `mf$mo_coeff`, e.g. localised
  orbitals; `orbital` must then be a column number.

- isolevel:

  Isosurface value; `addDensity()` defaults to 0.02 for the total and
  0.005 for the spin density.

- color, opacity, name, param, material, theme:

  See
  [`addCube()`](https://akihav-utu.github.io/Ouroboros/reference/addCube.md);
  `name` defaults to the orbital name (e.g. `"HOMO"`) or `"density"`.

- nx, ny, nz, resolution, margin:

  Grid, see
  [`cubegen_orbital()`](https://akihav-utu.github.io/Ouroboros/reference/cubegen_orbital.md).
  The default 60 points per axis gives about 2.7 MB of cube text per
  surface. The margin (Bohr) is larger than PySCF's default of 3, which
  can cut off diffuse orbitals such as pi\* at 0.05; a warning is given
  when the surface reaches the edge of the grid.

- digits:

  Significant digits of the grid values sent to the viewer.

- dm:

  Density matrix instead of `mf$make_rdm1()`.

- type:

  `"total"` or `"spin"` (alpha minus beta) density.

## Value

The widget.

## Examples

``` r
if (FALSE) { # \dontrun{
library(RPySCF)
mol <- gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
             basis = "6-31G", verbose = 0)
mf <- scf_RHF(mol)
mf$kernel()
NGLVieweR_mole(mf) |> addOrbital(mf, "HOMO")
NGLVieweR_mole(mf) |> addDensity(mf, isolevel = 0.1)
} # }
```
