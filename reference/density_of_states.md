# Density of states of a periodic calculation

The density of states (DOS) from the orbital energies of a k-point
calculation, broadened with Gaussians. With `kmesh`, the orbital
energies are computed non-self-consistently (`mf$get_bands()`) on a
denser Gamma-centred mesh than the SCF used, which gives a smoother DOS.

## Usage

``` r
density_of_states(
  mf,
  kmesh = NULL,
  sigma = 0.2,
  npoints = 1000,
  range = NULL,
  reference = NULL,
  project = NULL,
  vbm_band = NULL
)
```

## Arguments

- mf:

  A converged PySCF k-point mean-field object (restricted).

- kmesh:

  k-point mesh, e.g. `c(12, 12, 12)`; `NULL`: the SCF k-points.

- sigma:

  Gaussian width (standard deviation, eV). It should be at least the
  spacing of the band energies between neighbouring k-points; about 0.2
  eV for silicon with a 12 x 12 x 12 mesh.

- npoints:

  Number of energy points.

- range:

  Energy range (eV, relative to the reference); default from the lowest
  band (less 3 `sigma`) to 10 eV above the reference. (The highest bands
  of a Gaussian basis are not meaningful.)

- reference:

  Reference energy in Eh (e.g. `attr(bands, "reference_Eh")` from
  [`band_structure()`](https://akihav-utu.github.io/Ouroboros/reference/band_structure.md),
  so that both use the same zero); `NULL`: the valence-band maximum or
  Fermi level of these energies.

- project:

  Optional rows (atoms of the cell, 1-based) to project the DOS onto:
  each state counts with its Mulliken weight on the basis functions of
  these atoms (the projected DOS, e.g. of a dopant).

- vbm_band:

  Optional band number whose maximum over the k-points is the zero
  (instead of `reference`), e.g. the top valence band of the undoped
  host in a doped supercell (band 32 for 16 silicon atoms), so that
  doped and undoped crystals share the zero.

## Value

A data frame: `energy` (eV), `dos` (states per eV per cell, both spins),
`states` (integrated number of states up to the energy) and, with
`project`, `projected` (states per eV on those atoms). Attributes:
`reference`, `reference_Eh`, `nk`, `sigma`, `atoms` (atoms in the cell)
and, for a smeared calculation, `fermi` (the Fermi level relative to the
zero, eV).

## See also

[`band_structure()`](https://akihav-utu.github.io/Ouroboros/reference/band_structure.md),
[`plot_band_structure()`](https://akihav-utu.github.io/Ouroboros/reference/plot_band_structure.md),
[`plot_dos()`](https://akihav-utu.github.io/Ouroboros/reference/plot_dos.md).
