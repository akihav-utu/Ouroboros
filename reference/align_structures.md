# Superpose two protein structures

`align_structures()` superposes `x` on `reference` by their Calpha
atoms, e.g. an AlphaFold model on a PDB entry, or two PDB entries of one
protein. The residues are matched by a global sequence alignment with
free end gaps (a PDB entry often holds only part of the UniProt
sequence, and the residue numbers may differ). The superposition
(Kabsch) is refined in `cycles` rounds that drop pairs farther apart
than `reject` times the current RMSD, so that flexible loops and termini
do not spoil the fit of the core.

## Usage

``` r
align_structures(
  x,
  reference,
  chain = NULL,
  ref_chain = NULL,
  cycles = 5,
  reject = 2
)
```

## Arguments

- x:

  Structure to move (`ouroboros_structure`, file path or text).

- reference:

  Structure to superpose on.

- chain, ref_chain:

  Chains of `x` and `reference` (default: the first chain of each).

- cycles:

  Refinement cycles.

- reject:

  Outlier rejection threshold, in units of the current RMSD.

## Value

An `ouroboros_alignment` list: `structure` (`x` moved, as PDB text),
`reference`, `residues` (aligned pairs: `chain_ref`, `resno_ref`,
`resname_ref`, `chain`, `resno`, `resname`, `distance` in Angstrom,
`core`, and `b`, the B-factor or pLDDT of `x`), `rmsd` (all pairs),
`rmsd_core`, `n_aligned`, `n_core`, `identity` (fraction of identical
aligned residues), `rotation` and `translation` (`x_new = R x + t`).

## Details

Show the result with
[`NGLVieweR_structure()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_structure.md)
and
[`addStructure()`](https://akihav-utu.github.io/Ouroboros/reference/addStructure.md);
with `color = "deviation"` the moved structure is coloured by the
per-residue Calpha distance.

## References

W. Kabsch, A solution for the best rotation to relate two sets of
vectors, Acta Cryst. A32, 922 (1976).
[doi:10.1107/S0567739476001873](https://doi.org/10.1107/S0567739476001873)

## Examples

``` r
if (FALSE) { # \dontrun{
pdb <- rcsb_structure("3RY2")
af <- uniprot_structure("P22629", source = "alphafold")
al <- align_structures(af, pdb)
al
NGLVieweR_structure(pdb, color = "lightgrey") |> addStructure(al, color = "deviation")
} # }
```
