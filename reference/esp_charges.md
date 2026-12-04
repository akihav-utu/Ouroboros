# Atomic charges fitted to the electrostatic potential

Merz-Kollman (Singh and Kollman, 1984) charges: the molecular
electrostatic potential
([`mep_points()`](https://akihav-utu.github.io/Ouroboros/reference/mep_points.md))
is computed on points on spheres of `shells` times the van der Waals
radius around each atom (points inside another atom's sphere of the same
shell are dropped), and atomic point charges are fitted to it by least
squares with the total charge fixed. With `dipole = TRUE` the charges
also reproduce the dipole moment of the density exactly. Unlike Mulliken
charges, ESP charges hardly depend on the basis set, but buried atoms
(such as the carbon of CH4) are poorly determined by the potential
outside the molecule.

## Usage

``` r
esp_charges(
  mf,
  dm = NULL,
  shells = c(1.4, 1.6, 1.8, 2),
  density = 1,
  radii = NULL,
  dipole = FALSE
)
```

## Arguments

- mf:

  A converged mean-field object (or a `Mole` with `dm`).

- dm:

  Density matrix instead of `mf`'s (e.g. a CCSD density).

- shells:

  Radii of the point shells relative to the van der Waals radii.

- density:

  Points per square Angstrom on each shell.

- radii:

  Named van der Waals radii (Angstrom) replacing the defaults
  (Merz-Kollman: H 1.20, C 1.50, N 1.50, O 1.40, F 1.35, others Bondi).

- dipole:

  Also constrain the charges to the dipole moment.

## Value

A numeric vector with one charge per atom, named by the atom labels,
with attributes `rms` (root-mean-square error of the fitted potential,
Hartree per unit charge), `rrms` (relative to the rms potential),
`n_points`, and `points` (data frame `x`, `y`, `z` in Angstrom, `V` and
`V_fit`).

## See also

[`atomic_charges()`](https://akihav-utu.github.io/Ouroboros/reference/atomic_charges.md),
[`addAtomValues()`](https://akihav-utu.github.io/Ouroboros/reference/addAtomValues.md).

## Examples

``` r
if (FALSE) { # \dontrun{
library(RPySCF)
mol <- gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
             basis = "aug-cc-pVDZ", verbose = 0)
mf <- dft_RKS(mol, xc = "b3lyp")
mf$kernel()
esp_charges(mf)
} # }
```
