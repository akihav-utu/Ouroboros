# Atomic charges and spin populations

`atomic_charges()` returns Mulliken charges (`mf$mulliken_pop()`),
Mulliken charges on meta-Lowdin orthogonalised AOs
(`mf$mulliken_meta()`, PySCF's recommended population analysis), or
charges from intrinsic atomic orbitals (IAO; Knizia 2013: the occupied
orbitals expressed in a minimal basis of polarised atomic orbitals,
`pyscf.lo.iao`), which hardly depend on the basis set. For charges
fitted to the electrostatic potential see
[`esp_charges()`](https://akihav-utu.github.io/Ouroboros/reference/esp_charges.md).
`spin_populations()` returns the Mulliken spin population of each atom
of an open-shell result (`pyscf.scf.uhf.mulliken_spin_pop`). Both need
'RPySCF'.

## Usage

``` r
atomic_charges(mf, method = c("mulliken", "meta_lowdin", "iao"))

spin_populations(mf)
```

## Arguments

- mf:

  A PySCF mean-field object.

- method:

  `"mulliken"`, `"meta_lowdin"` or `"iao"`.

## Value

A numeric vector with one value per atom, named by the atom labels.

## See also

[`addAtomValues()`](https://akihav-utu.github.io/Ouroboros/reference/addAtomValues.md).
