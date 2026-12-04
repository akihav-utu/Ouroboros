# Molecules from PySCF objects

Converts a PySCF `Mole` (or `pbc` `Cell`) created with 'RPySCF', or any
PySCF object with a `mol` attribute (SCF, CC, CASSCF, ...), to an
`ouroboros_molecule`. Coordinates come from
`mol$atom_coords(unit = "Angstrom")`, element symbols from
`mol$atom_pure_symbol(i)` and labels from `mol$atom_symbol(i)`. PySCF
has no bonds; they are guessed when needed
([`guess_bonds()`](https://akihav-utu.github.io/Ouroboros/reference/guess_bonds.md)).

## Usage

``` r
# S3 method for class 'pyscf.gto.mole.Mole'
as_molecule(x, ...)

# S3 method for class 'python.builtin.object'
as_molecule(x, ...)
```

## Arguments

- x:

  A PySCF object.

- ...:

  Unused.

## Value

An `ouroboros_molecule`.
