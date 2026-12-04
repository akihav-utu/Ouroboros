# Molecules from InChI, and InChI or SMILES from molecules

`inchi_molecule()` builds a 3-D structure from an InChI with RDKit, in
the same way as
[`smiles_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/smiles_molecule.md)
(hydrogens, ETKDG embedding with a fixed seed, MMFF94 or UFF clean-up).
The InChI fixes the connectivity, charges and stereochemistry; note that
standard InChI (`InChI=1S/`) normalises mobile hydrogens, so the
tautomer RDKit builds is one of the equivalent ones (give a SMILES when
the tautomer matters).

## Usage

``` r
inchi_molecule(
  inchi,
  seed = 42,
  forcefield = c("MMFF", "UFF", "none"),
  max_iters = 2000,
  title = inchi
)

molecule_inchi(x, key = FALSE, charge = NULL)

molecule_smiles(x, isomeric = TRUE, charge = NULL)
```

## Arguments

- inchi:

  An InChI string (`"InChI=1S/..."`).

- seed:

  Random seed of the embedding.

- forcefield:

  `"MMFF"`, `"UFF"` or `"none"` (embedded coordinates only).

- max_iters:

  Maximum force-field iterations.

- title:

  Title of the molecule; defaults to the SMILES.

- x:

  A molecule or anything
  [`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
  accepts.

- key:

  `TRUE` to return the InChIKey instead of the InChI.

- charge:

  Total charge, used only for molecules without bonds; defaults to the
  sum of the formal charges (give e.g. `mol$charge` for a PySCF `Mole`).

- isomeric:

  For `molecule_smiles()`: include stereochemistry.

## Value

`inchi_molecule()`: an `ouroboros_molecule` whose `properties` hold
`inchi`, `inchikey`, `smiles`, `forcefield` and `cip`.
`molecule_inchi()`, `molecule_smiles()`: a string.

## Details

`molecule_inchi()` and `molecule_smiles()` go the other way: anything
[`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
accepts (SDF, MOL2, XYZ, PDB, a PySCF `Mole`, ...) is handed to RDKit
and the standard InChI, InChIKey or canonical SMILES is returned.
Molecules with a bond table (SDF, MOL2, PubChem, SMILES) are passed as a
MOL block, so their bond orders and formal charges are used; molecules
without bonds (XYZ, PySCF) get bonds and bond orders from RDKit's
`DetermineBonds()` (connectivity from distances, then bond orders, as in
xyz2mol), which needs the total `charge` for ions. Stereochemistry is
taken from the 3-D coordinates.

The InChI is useful as a database key:
[`pubchem_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_cids.md)
accepts it with `namespace = "inchi"`, and the InChIKey with
`namespace = "inchikey"`.

Needs the Python package `rdkit` (see
[`smiles_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/smiles_molecule.md)).

## See also

[`smiles_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/smiles_molecule.md),
[`pubchem_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_cids.md),
[`read_mol2()`](https://akihav-utu.github.io/Ouroboros/reference/read_mol2.md).

## Examples

``` r
if (FALSE) { # \dontrun{
ala <- inchi_molecule("InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1",
                      title = "L-alanine")
attr(ala, "properties")$cip      # "S"
molecule_inchi(ala, key = TRUE)  # QNAYBMKLOCPYGJ-REOHCLBHSA-N
molecule_smiles(ala)
# from an XYZ file (no bonds)
molecule_inchi(write_xyz(ala))
} # }
```
