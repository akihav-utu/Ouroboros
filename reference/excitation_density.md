# Excitation densities

`excitation_density()` gives the density matrix (AO basis) of an excited
state of a TDDFT, TDA or TDHF calculation (PySCF `td` object;
restricted, singlet): the unrelaxed **difference density** (excited
minus ground state; where an electron goes to and comes from, so it
shows charge transfer) or the **transition density** (its integral with
the dipole operator is the transition dipole, so it shows why a
transition is bright or dark). `addExcitationDensity()` draws it as
positive and negative isosurfaces.

## Usage

``` r
excitation_density(td, state = 1, type = c("difference", "transition"))

addExcitationDensity(
  NGLVieweR,
  td,
  state = 1,
  type = c("difference", "transition"),
  isolevel = 0.002,
  color = c("blue", "red"),
  opacity = 0.6,
  name = NULL,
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

- td:

  A PySCF TDDFT/TDA/TDHF object after
  [`kernel()`](https://rdrr.io/r/stats/kernel.html).

- state:

  Excited state number (1 = lowest).

- type:

  `"difference"` or `"transition"`.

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

- nx, ny, nz, resolution, margin:

  Grid, see
  [`cubegen_orbital()`](https://akihav-utu.github.io/Ouroboros/reference/cubegen_orbital.md).
  The default 60 points per axis gives about 2.7 MB of cube text per
  surface. The margin (Bohr) is larger than PySCF's default of 3, which
  can cut off diffuse orbitals such as pi\* at 0.05; a warning is given
  when the surface reaches the edge of the grid.

- digits:

  Significant digits of the grid values sent to the viewer.

## Value

`excitation_density()`: a matrix (AO basis). `addExcitationDensity()`:
the widget, with the excitation energy (eV) in
`attr(widget, "energy_ev")`.

## Details

For the difference density, positive (electron gain in the excited
state) is the first colour and negative (loss) the second.

## Examples

``` r
if (FALSE) { # \dontrun{
mol <- RPySCF::gto_M(atom = as_atom(pubchem_molecule("formaldehyde")), basis = "6-31g*")
mf <- RPySCF::dft_RKS(mol); mf$xc <- "b3lyp"; mf$kernel()
td <- mf$TDA(); td$nstates <- 3L; td$kernel()
NGLVieweR_mole(mf) |> addExcitationDensity(td, state = 1)
} # }
```
