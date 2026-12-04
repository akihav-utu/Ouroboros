# Convert objects to molecules

Methods exist for: `ouroboros_molecule` (returned as is); data frames
with the columns `symbol` (or `element`), `x`, `y`, `z` and optionally
`label`, `formal_charge`; character file paths or file contents in
SDF/MOL, MOL2, XYZ, PDB or CIF format (small-molecule CIF with
[`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md),
mmCIF with
[`read_structure()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_structure.md)),
cube or molden files (format from `format`, the file extension, or the
contents), and InChI strings (built with
[`inchi_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/inchi_molecule.md),
needs RDKit); `ouroboros_cube` (the atoms in the cube file); and PySCF
`Mole`, `Cell` and SCF objects created with 'RPySCF' (coordinates from
`mol$atom_coords(unit = "Angstrom")`, symbols from `atom_pure_symbol()`,
labels from `atom_symbol()`; no bonds, see
[`guess_bonds()`](https://akihav-utu.github.io/Ouroboros/reference/guess_bonds.md)).

## Usage

``` r
as_molecule(x, ...)

# S3 method for class 'character'
as_molecule(x, format = NULL, ...)
```

## Arguments

- x:

  Object to convert.

- ...:

  Passed to the reader for character input (e.g. `record`).

- format:

  For character input: `"sdf"`, `"mol"`, `"mol2"`, `"xyz"`, `"pdb"`,
  `"cif"`, `"cube"`, `"molden"` or `"inchi"`.

## Value

An `ouroboros_molecule` (see
[`molecule()`](https://akihav-utu.github.io/Ouroboros/reference/molecule.md)).
