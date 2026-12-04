# Superpose a molecule on a reference by matching atoms

Finds which heavy atoms of `x` correspond to heavy atoms of `reference`
from the bond graphs (same element, every bond of `x` also a bond of the
reference; the reference may have more atoms, e.g. a nucleotide for a
nucleobase or a whole base pair from a DNA structure), takes the match
with the smallest RMSD and superposes `x` on it with the Kabsch
algorithm. This places e.g. a benchmark geometry of a base pair into a
crystal structure, and names its atoms.

## Usage

``` r
align_molecule(
  x,
  reference,
  labels = TRUE,
  bond_orders = labels,
  max_matches = 5000
)
```

## Arguments

- x:

  The molecule to move (anything
  [`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
  accepts).

- reference:

  The molecule to superpose on.

- labels:

  Copy the labels of the matched reference atoms to `x`. Hydrogens take
  the label of the nearest reference hydrogen on the matched heavy atom
  (when the reference has hydrogens).

- bond_orders:

  Copy the bond orders of the reference (e.g. the Kekule structure of an
  RCSB chemical component,
  [`rcsb_chem_comp()`](https://akihav-utu.github.io/Ouroboros/reference/rcsb_chem_comp.md))
  to the bonds between matched heavy atoms.

- max_matches:

  Largest number of graph matches to compare.

## Value

`x` with new coordinates (and labels). `attr(, "alignment")` is a list
with `rmsd` (Angstrom, over the matched heavy atoms), `map` (a data
frame of matched atom numbers `atom`, `reference`) and the `rotation`
and `translation` applied.

## References

Kabsch W (1976). A solution for the best rotation to relate two sets of
vectors. Acta Cryst A 32, 922-923.
[doi:10.1107/S0567739476001873](https://doi.org/10.1107/S0567739476001873)
