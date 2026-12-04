# Band structure of a periodic calculation

Orbital energies along a k-point path
([`kpath()`](https://akihav-utu.github.io/Ouroboros/reference/kpath.md))
from a converged PySCF k-point mean-field calculation (e.g.
`pbc.dft$KRKS`), computed non-self-consistently with the density of the
SCF (`mf$get_bands()`). Energies are in eV relative to the valence-band
maximum (insulators and semiconductors; the highest occupied band over
the path and the SCF k-points) or to the Fermi level (calculations with
smearing, e.g.
`pyscf_import("pbc.scf")$addons$smearing_(mf, sigma = 0.01)`; the Fermi
level is found from the SCF orbital energies, since PySCF does not keep
it).

## Usage

``` r
band_structure(mf, path = NULL, npoints = 100)
```

## Arguments

- mf:

  A converged PySCF k-point mean-field object (restricted).

- path:

  A k-point path from
  [`kpath()`](https://akihav-utu.github.io/Ouroboros/reference/kpath.md);
  default the standard path of the cell's lattice.

- npoints:

  Number of k-points of the default path.

## Value

A data frame with one row per k-point and band: `distance` (1/Angstrom),
`k` (index), `band`, `energy` (eV, relative to the reference),
`occupied` (for a metal: below the Fermi level). Attributes: `ticks`,
`reference` ("valence-band maximum" or "Fermi level"), `reference_Eh`,
`nocc`, and for an insulator `gap` (a list with the band gap, direct
gap, their k-points along the path, in eV).

## See also

[`kpath()`](https://akihav-utu.github.io/Ouroboros/reference/kpath.md),
[`density_of_states()`](https://akihav-utu.github.io/Ouroboros/reference/density_of_states.md),
[`plot_band_structure()`](https://akihav-utu.github.io/Ouroboros/reference/plot_band_structure.md).

## Examples

``` r
if (FALSE) { # \dontrun{
f <- system.file("extdata", "cod", "9011998.cif", package = "Ouroboros")
cell <- pyscf_cell(primitive_cell(read_cif(f, expand = "cell")), basis = "gth-dzvp",
                   pseudo = "gth-pbe", verbose = 0L)
mf <- RPySCF::pyscf_import("pbc.dft")$KRKS(cell, cell$make_kpts(c(4L, 4L, 4L)))
mf$xc <- "pbe"
mf$kernel()
bands <- band_structure(mf)
plot_band_structure(bands)
} # }
```
