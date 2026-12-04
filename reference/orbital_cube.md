# Orbital cube

Computes one orbital on a grid with `pyscf.tools.cubegen.orbital` and
returns it as an `ouroboros_cube`, e.g. for
[`addCube()`](https://akihav-utu.github.io/Ouroboros/reference/addCube.md),
[`write_cube()`](https://akihav-utu.github.io/Ouroboros/reference/read_cube.md)
or cube arithmetic. Arguments as in
[`addOrbital()`](https://akihav-utu.github.io/Ouroboros/reference/addOrbital.md).

## Usage

``` r
orbital_cube(
  mf,
  orbital = "HOMO",
  spin = c("alpha", "beta"),
  mo_coeff = NULL,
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

- orbital:

  An orbital name (`"HOMO"`, `"LUMO+1"`, ...; see
  [`orbital_index()`](https://akihav-utu.github.io/Ouroboros/reference/orbital_index.md))
  or an R column number of `mo_coeff`.

- spin:

  `"alpha"` or `"beta"` orbitals of unrestricted results.

- mo_coeff:

  Orbital coefficients to use instead of `mf$mo_coeff`, e.g. localised
  orbitals; `orbital` must then be a column number.

- nx, ny, nz, resolution, margin:

  Grid, see
  [`cubegen_orbital()`](https://akihav-utu.github.io/Ouroboros/reference/cubegen_orbital.md).
  The default 60 points per axis gives about 2.7 MB of cube text per
  surface. The margin (Bohr) is larger than PySCF's default of 3, which
  can cut off diffuse orbitals such as pi\* at 0.05; a warning is given
  when the surface reaches the edge of the grid.

## Value

An `ouroboros_cube`.
