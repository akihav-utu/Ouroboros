# Electron density of a periodic calculation as a cube

The electron density of a converged PySCF k-point calculation on the
cell's uniform grid (`mf$get_rho()`), as an `ouroboros_cube` that covers
the whole cell (the grid is closed periodically, so isosurfaces reach
the cell faces) and can be drawn with
[`addCube()`](https://akihav-utu.github.io/Ouroboros/reference/addCube.md)
on
[`NGLVieweR_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_crystal.md).
With GTH pseudopotentials this is the **valence** density. With
`reference = "atoms"`, the superposition of spherical free-atom
densities (PySCF's atomic initial guess,
`mf$get_init_guess(key = "atom")`) is subtracted: the density that moves
into the bonds.

## Usage

``` r
cell_density_cube(mf, reference = c("none", "atoms"))
```

## Arguments

- mf:

  A converged PySCF k-point mean-field object (restricted).

- reference:

  `"none"` (the density) or `"atoms"` (the density minus the
  superposition of free-atom densities).

## Value

An `ouroboros_cube` (values in electrons per Bohr^3) whose `molecule`
holds the atoms of the cell (with its `cell` attribute).

## Details

The grid sum times the voxel volume equals the number of electrons up to
the resolution of the grid (exact for silicon with gth-dzvp; about 1 %
off for coarse grids of minimal basis sets).

## See also

[`addCube()`](https://akihav-utu.github.io/Ouroboros/reference/addCube.md),
[`NGLVieweR_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_crystal.md),
[`pyscf_cell()`](https://akihav-utu.github.io/Ouroboros/reference/pyscf_cell.md).
