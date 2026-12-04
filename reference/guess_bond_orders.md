# Bond orders from coordinates

`guess_bond_orders()` assigns bonds, bond orders (Kekule form) and
formal charges from the 3-D coordinates alone, with RDKit's
`DetermineBonds()` (connectivity from distances, then bond orders as in
xyz2mol). It works fragment by fragment
([`molecule_fragments()`](https://akihav-utu.github.io/Ouroboros/reference/molecule_fragments.md))
or by the groups in `by`, e.g. the `molecule` column of a crystal from
[`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md).
Use it for XYZ files, PySCF molecules and crystal structures, which have
no bond orders, so that viewers show double and triple bonds. Fragments
RDKit cannot assign (unusual valences, metals, cut networks) keep single
bonds from
[`guess_bonds()`](https://akihav-utu.github.io/Ouroboros/reference/guess_bonds.md).

## Usage

``` r
guess_bond_orders(x, charge = NULL, by = NULL, quiet = FALSE)
```

## Arguments

- x:

  A molecule or anything
  [`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
  accepts.

- charge:

  Charge of each fragment (recycled); defaults to the sum of the formal
  charges in each fragment.

- by:

  `NULL` (fragments from bonds guessed by distance) or a vector with one
  group label per atom.

- quiet:

  Do not report fragments that kept single bonds.

## Value

The molecule with a bond table (`order` 1, 2 or 3) and the formal
charges RDKit assigned; `attr(x, "properties")$bond_orders` is `TRUE`
for the fragments that were assigned.

## Details

Needs the Python package `rdkit` (see
[`smiles_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/smiles_molecule.md)).

## See also

[`guess_bonds()`](https://akihav-utu.github.io/Ouroboros/reference/guess_bonds.md),
[`molecule_inchi()`](https://akihav-utu.github.io/Ouroboros/reference/inchi_molecule.md),
[`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md).

## Examples

``` r
if (FALSE) { # \dontrun{
m <- read_xyz(write_xyz(smiles_molecule("C=CC#N")))   # no bonds
attr(guess_bond_orders(m), "bonds")
} # }
```
