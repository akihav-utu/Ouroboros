# Load a molden file with PySCF

Wrapper of `pyscf.tools.molden.load`. Molden files are written by many
programs (ORCA, Psi4, Molpro, Q-Chem, Turbomole via tm2molden, ...), so
this is the route to show their orbitals: the result can be given to
[`addOrbital()`](https://akihav-utu.github.io/Ouroboros/reference/addOrbital.md),
[`addDensity()`](https://akihav-utu.github.io/Ouroboros/reference/addOrbital.md),
[`orbital_index()`](https://akihav-utu.github.io/Ouroboros/reference/orbital_index.md)
and
[`mo_table()`](https://akihav-utu.github.io/Ouroboros/reference/mo_table.md)
in place of a PySCF mean-field object. Needs 'RPySCF'.

## Usage

``` r
molden_load(moldenfile)
```

## Arguments

- moldenfile:

  Path of the molden file.

## Value

A list of class `pyscf_molden` with PySCF's names: `mol` (a PySCF
`Mole`), `mo_energy`, `mo_coeff`, `mo_occ`, `irrep_labels`, `spins`. For
unrestricted files `mo_energy`, `mo_coeff` and `mo_occ` are lists of
alpha and beta parts.
