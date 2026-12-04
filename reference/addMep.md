# Add the electrostatic potential on a density surface

Computes the electron density and the molecular electrostatic potential
(`pyscf.tools.cubegen.density` and `.mep`) on the same grid and draws
the density isosurface at `isolevel`, coloured by the potential (NGL's
`colorScheme = "volume"`). With NGL's `"rwb"` scale, negative potential
(electron-rich regions) is red and positive potential blue. Needs
'RPySCF', unless the two cubes are given (`density`, `potential`), e.g.
from
[`density_cube()`](https://akihav-utu.github.io/Ouroboros/reference/density_cube.md)
and
[`mep_cube()`](https://akihav-utu.github.io/Ouroboros/reference/density_cube.md)
or cube files of another program.

## Usage

``` r
addMep(
  NGLVieweR,
  mf,
  dm = NULL,
  isolevel = 0.002,
  domain = NULL,
  colorScale = "rwb",
  opacity = 0.7,
  name = "mep",
  nx = 60,
  ny = 60,
  nz = 60,
  resolution = NULL,
  margin = 5,
  digits = 4,
  param = list(),
  point_charges = NULL,
  material = NULL,
  density = NULL,
  potential = NULL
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

- dm:

  Density matrix instead of `mf$make_rdm1()`.

- isolevel:

  Density of the surface in e/Bohr^3 (0.002 is close to the van der
  Waals surface).

- domain:

  Potential values at the ends of the colour scale.

- colorScale:

  A scale of
  [`color_scale()`](https://akihav-utu.github.io/Ouroboros/reference/color_scale.md)
  (`"rwb"`, the default, or `"gaussview"`), another NGL colour scale
  name, or a vector of colours from the most negative to the most
  positive potential.

- opacity:

  Surface opacity (0-1); the default (0.7, or the material's) lets the
  molecule show through.

- name:

  Name of the surface representation.

- nx, ny, nz, resolution:

  Grid, see
  [`cubegen_orbital()`](https://akihav-utu.github.io/Ouroboros/reference/cubegen_orbital.md).

- margin:

  Space around the molecule in Bohr; the 0.002 surface needs about 5.

- digits:

  Significant digits of the grid values sent to the viewer.

- param:

  Further NGL surface parameters.

- point_charges:

  Instead of the molecule's own potential, colour the surface by the
  potential of these point charges (a data frame with `x`, `y`, `z` in
  Angstrom and `charge`, e.g.
  [`protein_charges()`](https://akihav-utu.github.io/Ouroboros/reference/protein_charges.md)):
  for a ligand, the electrostatic potential the protein creates on its
  surface. Where it is positive (blue), the protein favours negative
  charge of the ligand, and vice versa.

- material:

  Material preset of the surface, see
  [`ngl_material()`](https://akihav-utu.github.io/Ouroboros/reference/ngl_material.md);
  the colours come from the potential.

- density, potential:

  Cubes
  ([`read_cube()`](https://akihav-utu.github.io/Ouroboros/reference/read_cube.md)
  objects or cube files) to use instead of computing them from `mf`: the
  surface is the `density` isosurface, coloured by `potential` on the
  same grid. Any pair of cubes on one grid works, e.g. a surface
  coloured by an index cube with a colour per value. With `density` and
  `point_charges`, the potential comes from the charges. `mf` may then
  be `NULL`.

## Value

The widget. The domain used is in `attr(widget, "mep_domain")`.

## Details

The potential is in atomic units (Hartree per unit charge). By default
the colour domain is symmetric, `c(-m, m)`, where `m` is the 98th
percentile of `|potential|` on grid points near the surface.
