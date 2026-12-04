# Cube files with PySCF's cubegen

Thin wrappers of `pyscf.tools.cubegen.orbital`, `.density` and `.mep`,
with PySCF's argument names and defaults. They write a Gaussian cube
file (grid in Bohr) that
[`read_cube()`](https://akihav-utu.github.io/Ouroboros/reference/read_cube.md),
[`addCube()`](https://akihav-utu.github.io/Ouroboros/reference/addCube.md)
or any other program can read. They need 'RPySCF' and a Python with
PySCF.

## Usage

``` r
cubegen_orbital(
  mol,
  outfile,
  coeff,
  nx = 80,
  ny = 80,
  nz = 80,
  resolution = NULL,
  margin = 3
)

cubegen_density(
  mol,
  outfile,
  dm,
  nx = 80,
  ny = 80,
  nz = 80,
  resolution = NULL,
  margin = 3
)

cubegen_mep(
  mol,
  outfile,
  dm,
  nx = 80,
  ny = 80,
  nz = 80,
  resolution = NULL,
  margin = 3
)
```

## Arguments

- mol:

  A PySCF `Mole` (an SCF object is replaced by its `mol`).

- outfile:

  Path of the cube file to write.

- coeff:

  Orbital coefficients in the AO basis: one column of `mo_coeff`, e.g.
  `mf$mo_coeff[, orbital_index(mf, "HOMO")]`.

- nx, ny, nz:

  Number of grid points per axis.

- resolution:

  Grid spacing in Bohr; overrides `nx`, `ny`, `nz`.

- margin:

  Space around the molecule in Bohr.

- dm:

  Density matrix in the AO basis (2-D). For unrestricted results use
  `dm[1, , ] + dm[2, , ]` (total) or `dm[1, , ] - dm[2, , ]` (spin).

## Value

`outfile`, invisibly.

## See also

[`addOrbital()`](https://akihav-utu.github.io/Ouroboros/reference/addOrbital.md),
[`addDensity()`](https://akihav-utu.github.io/Ouroboros/reference/addOrbital.md),
[`molden_from_scf()`](https://akihav-utu.github.io/Ouroboros/reference/molden_from_scf.md).
