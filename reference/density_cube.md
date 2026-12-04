# Density and potential cubes

`density_cube()` and `mep_cube()` compute the electron density and the
molecular electrostatic potential on a grid with
`pyscf.tools.cubegen.density` and `.mep` and return them as
`ouroboros_cube`s (Bohr, atomic units), e.g. for
[`addCube()`](https://akihav-utu.github.io/Ouroboros/reference/addCube.md),
[`electric_field()`](https://akihav-utu.github.io/Ouroboros/reference/electric_field.md)
or cube arithmetic. The grid depends only on the atoms of the `Mole`
(ghost atoms included), `nx`, `ny`, `nz`, `resolution` and `margin`, so
molecules with the same atom positions give cubes on the same grid.
Needs 'RPySCF'.

## Usage

``` r
density_cube(
  mf,
  dm = NULL,
  nx = 60,
  ny = 60,
  nz = 60,
  resolution = NULL,
  margin = 5
)

mep_cube(
  mf,
  dm = NULL,
  nx = 60,
  ny = 60,
  nz = 60,
  resolution = NULL,
  margin = 5
)
```

## Arguments

- mf:

  A converged PySCF mean-field object
  ([`scf_RHF()`](https://rdrr.io/pkg/RPySCF/man/scf_RHF.html),
  [`dft_UKS()`](https://rdrr.io/pkg/RPySCF/man/dft_UKS.html), ...), the
  result of
  [`molden_load()`](https://akihav-utu.github.io/Ouroboros/reference/molden_load.md),
  or a `Mole` together with `mo_coeff` (or `dm`).

- dm:

  Density matrix instead of `mf$make_rdm1()`.

- nx, ny, nz, resolution, margin:

  Grid, see
  [`cubegen_orbital()`](https://akihav-utu.github.io/Ouroboros/reference/cubegen_orbital.md).
  The default 60 points per axis gives about 2.7 MB of cube text per
  surface. The margin (Bohr) is larger than PySCF's default of 3, which
  can cut off diffuse orbitals such as pi\* at 0.05; a warning is given
  when the surface reaches the edge of the grid.

## Value

An `ouroboros_cube`.
