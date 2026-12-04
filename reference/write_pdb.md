# Read and write PDB files

`write_pdb()` writes the atoms as `HETATM` records with `CONECT` bonds
(guessed when the molecule has none); double and triple bonds are
written by repeating the partner in the `CONECT` record, which NGL and
`read_pdb()` read as the bond order. With `residue_per_atom = TRUE` each
atom is its own residue (residue number = atom number), so that
per-residue NGLVieweR functions such as
[`NGLVieweR::colorByValue()`](https://rdrr.io/pkg/NGLVieweR/man/colorByValue.html)
act on single atoms. A molecule with a `molecule` column (crystals from
[`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md))
gets one residue per molecule. A molecule with a unit cell (attribute
`cell`, see
[`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md))
gets a `CRYST1` record, with space group P 1 when the symmetry has been
expanded, so NGL can draw the cell. A `bfactor` column is written to the
B-factor field (e.g. values for NGL's `"bfactor"` colour scheme).
`read_pdb()` reads `ATOM`/`HETATM` records and `CONECT` bonds of the
first model.

## Usage

``` r
write_pdb(x, file = NULL, resname = "MOL", residue_per_atom = FALSE)

read_pdb(x)
```

## Arguments

- x:

  For `read_pdb()`: a file path or file contents. For `write_pdb()`:
  anything
  [`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
  accepts, or a list of molecules with the same atoms, written as models
  (`MODEL`/`ENDMDL`), e.g. a trajectory.

- file:

  `NULL` to return the text, or a file path to write.

- resname:

  Residue name (3 characters).

- residue_per_atom:

  Put every atom in its own residue.

## Value

`read_pdb()`: an `ouroboros_molecule`. `write_pdb()`: the text
(invisibly when `file` is given).
