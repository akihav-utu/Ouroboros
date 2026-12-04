# Atoms of a protein structure

`structure_atoms()` reads the atom records of a structure (PDB or mmCIF)
into a data frame with the PDB names: `record` (`"ATOM"`, `"HETATM"`),
`serial`, `atom` (atom name), `altloc`, `resname`, `chain`, `resno`,
`icode`, `x`, `y`, `z` (Angstrom), `occupancy`, `b` (B-factor; pLDDT for
AlphaFold models), `element` and `model`. For mmCIF the author fields
(`auth_asym_id`, `auth_seq_id`, ...) are used, as in PDB files.

## Usage

``` r
structure_atoms(x, altloc = "first", hydrogens = TRUE, model = 1)
```

## Arguments

- x:

  An `ouroboros_structure`
  ([`rcsb_structure()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md),
  [`uniprot_structure()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md),
  [`read_structure()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_structure.md)),
  or a file path or text.

- altloc:

  Alternate locations: `"first"` keeps, per residue, the atoms without
  an alternate location and those of the first one (usually `"A"`); a
  letter keeps that one; `"all"` keeps all.

- hydrogens:

  Keep hydrogen (and deuterium) atoms.

- model:

  Model number to keep (NMR ensembles, trajectories), or `NULL` for all.

## Value

A data frame, one row per atom.

## Examples

``` r
pdb <- c(
  "ATOM      1  N   GLY A   1      -0.966   0.493   1.500  1.00 10.00           N",
  "ATOM      2  CA  GLY A   1       0.257   0.418   0.692  1.00 10.00           C",
  "ATOM      3  C   GLY A   1      -0.094   0.017  -0.716  1.00 10.00           C",
  "ATOM      4  O   GLY A   1      -1.056  -0.682  -0.923  1.00 10.00           O")
structure_atoms(paste(pdb, collapse = "\n"))
#>   record serial atom altloc resname chain resno icode      x      y      z
#> 1   ATOM      1    N            GLY     A     1       -0.966  0.493  1.500
#> 2   ATOM      2   CA            GLY     A     1        0.257  0.418  0.692
#> 3   ATOM      3    C            GLY     A     1       -0.094  0.017 -0.716
#> 4   ATOM      4    O            GLY     A     1       -1.056 -0.682 -0.923
#>   occupancy  b element model
#> 1         1 10       N     1
#> 2         1 10       C     1
#> 3         1 10       C     1
#> 4         1 10       O     1
```
