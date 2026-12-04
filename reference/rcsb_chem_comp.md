# Chemical components from the RCSB PDB

`rcsb_chem_comp()` reads an entry of the wwPDB Chemical Component
Dictionary (CCD), the reference chemistry of every residue and ligand in
the PDB: atom names (as in PDB files), elements, formal charges, bond
orders, leaving atoms and ideal 3-D coordinates with hydrogens. The 20
standard amino acids are included in Ouroboros (CCD files, CC0); other
components are downloaded from <https://files.rcsb.org> and kept for the
session.
[`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
gives the ideal geometry as a molecule.

## Usage

``` r
rcsb_chem_comp(id)
```

## Arguments

- id:

  A CCD identifier, e.g. `"BTN"` (biotin), `"HEM"`, `"ATP"`.

## Value

An `rcsb_chem_comp` list: `id`, `name`, `formula`, `atoms` (data frame
`atom`, `element`, `charge`, `aromatic`, `leaving`, `x`, `y`, `z` (ideal
coordinates)) and `bonds` (data frame `atom_1`, `atom_2`, `order`,
`aromatic`).

## References

J. D. Westbrook, C. Shao, Z. Feng, M. Zhuravleva, S. Velankar and J.
Young, The chemical component dictionary: complete descriptions of
constituent molecules in experimentally determined 3D macromolecules in
the Protein Data Bank, Bioinformatics 31, 1274 (2015).
[doi:10.1093/bioinformatics/btu789](https://doi.org/10.1093/bioinformatics/btu789)

## Examples

``` r
ala <- rcsb_chem_comp("ALA")
ala
#> <rcsb_chem_comp> ALA: ALANINE (C3 H7 N O2), 13 atoms, 12 bonds
as_molecule(ala)
#> <ouroboros_molecule> ALA: ALANINE: C3H7NO2, 13 atoms, 12 bonds
#>  symbol      x      y      z label formal_charge ghost
#>       N -0.966  0.493  1.500     N             0 FALSE
#>       C  0.257  0.418  0.692    CA             0 FALSE
#>       C -0.094  0.017 -0.716     C             0 FALSE
#>       O -1.056 -0.682 -0.923     O             0 FALSE
#>       C  1.204 -0.620  1.296    CB             0 FALSE
#>       O  0.661  0.439 -1.742   OXT             0 FALSE
#>       H -1.383 -0.425  1.482     H             0 FALSE
#>       H -0.676  0.661  2.452    H2             0 FALSE
#>       H  0.746  1.392  0.682    HA             0 FALSE
#>       H  1.459 -0.330  2.316   HB1             0 FALSE
#>       H  0.715 -1.594  1.307   HB2             0 FALSE
#>       H  2.113 -0.676  0.697   HB3             0 FALSE
#>       H  0.435  0.182 -2.647   HXT             0 FALSE
```
