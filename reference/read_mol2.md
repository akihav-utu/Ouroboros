# Read and write MOL2 files

MOL2 (Tripos) files hold atoms with SYBYL atom types (`C.ar`, `N.am`,
`O.co2`, ...) and partial charges, bonds with types `1`, `2`, `3`, `ar`
(aromatic), `am` (amide), `du`, `un` and `nc`, and optionally a
substructure (residue) table. They are common in docking and force-field
work. One file may hold several molecules (`@<TRIPOS>MOLECULE` records).

## Usage

``` r
read_mol2(x, record = 1)

write_mol2(x, file = NULL, title = NULL, charges = NULL, resname = "MOL")
```

## Arguments

- x:

  For `read_mol2()`: a file path or the file contents. For
  `write_mol2()`: anything
  [`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
  accepts.

- record:

  Which molecule of a multi-molecule file to read (1-based).

- file:

  `NULL` to return the text, or a file path to write.

- title:

  Molecule name; defaults to the molecule's `title`.

- charges:

  Partial charges to write; defaults to the column `partial_charge` when
  present, otherwise none (`NO_CHARGES`).

- resname:

  Substructure (residue) name.

## Value

`read_mol2()`: an `ouroboros_molecule` with the extra columns
`atom_type` and (with charges) `partial_charge`. `write_mol2()`: the
MOL2 text (invisibly when `file` is given).

## Details

`read_mol2()` takes the element from the atom type (the part before the
dot; the atom name when the type is `Du`, `Any`, ...); lone pairs (`LP`)
are dropped. Bond orders follow
[`molecule()`](https://akihav-utu.github.io/Ouroboros/reference/molecule.md):
`ar` becomes 4 (aromatic), `am`, `du` and `un` become 1, `nc` (not
connected) is dropped. The atom names become `label`; the SYBYL types
and partial charges are kept in the extra columns `atom_type` and
`partial_charge` (the latter only when the file has charges). MOL2 has
no formal-charge field. They are read from a `@<TRIPOS>UNITY_ATOM_ATTR`
section when there is one (as written by Open Babel and `write_mol2()`);
otherwise `N.4` atoms get +1, and in carboxylate and phosphate groups
(`O.co2`) one oxygen keeps a double bond and the others get a single
bond and charge -1.

`write_mol2()` assigns SYBYL atom types from the element, bond orders,
formal charges and neighbours (aromatic `.ar` needs aromatic bonds,
order 4; Kekulé structures are typed `.2`), marks amide C-N bonds `am`
and carboxylate C-O bonds `ar`, and writes formal charges to
`@<TRIPOS>UNITY_ATOM_ATTR`. Bonds are guessed with
[`guess_bonds()`](https://akihav-utu.github.io/Ouroboros/reference/guess_bonds.md)
when the molecule has none (all single). The types are good for display
and for reading the file back; they are not a force-field typing.

## See also

[`read_sdf()`](https://akihav-utu.github.io/Ouroboros/reference/read_sdf.md),
[`write_pdb()`](https://akihav-utu.github.io/Ouroboros/reference/write_pdb.md),
[`molecule_inchi()`](https://akihav-utu.github.io/Ouroboros/reference/inchi_molecule.md).

## Examples

``` r
acetate <- molecule(c("C", "C", "O", "O", "H", "H", "H"),
  x = c(0, 1.52, 2.15, 2.15, -0.36, -0.36, -0.36),
  y = c(0, 0, 1.09, -1.09, 1.03, -0.51, -0.51),
  z = c(0, 0, 0, 0, 0, 0.89, -0.89),
  formal_charge = c(0, 0, 0, -1, 0, 0, 0),
  bonds = data.frame(from = c(1, 2, 2, 1, 1, 1), to = c(2, 3, 4, 5, 6, 7),
                     order = c(1, 2, 1, 1, 1, 1)), title = "acetate")
txt <- write_mol2(acetate)
cat(txt)
#> @<TRIPOS>MOLECULE
#> acetate
#> 7 6 1 0 0
#> SMALL
#> NO_CHARGES
#> 
#> @<TRIPOS>ATOM
#>       1 C1           0.0000     0.0000     0.0000 C.3       1 MOL       0.0000
#>       2 C2           1.5200     0.0000     0.0000 C.2       1 MOL       0.0000
#>       3 O3           2.1500     1.0900     0.0000 O.co2     1 MOL       0.0000
#>       4 O4           2.1500    -1.0900     0.0000 O.co2     1 MOL       0.0000
#>       5 H5          -0.3600     1.0300     0.0000 H         1 MOL       0.0000
#>       6 H6          -0.3600    -0.5100     0.8900 H         1 MOL       0.0000
#>       7 H7          -0.3600    -0.5100    -0.8900 H         1 MOL       0.0000
#> @<TRIPOS>UNITY_ATOM_ATTR
#> 4 1
#> charge -1
#> @<TRIPOS>BOND
#>      1     1     2 1
#>      2     2     3 ar
#>      3     2     4 ar
#>      4     1     5 1
#>      5     1     6 1
#>      6     1     7 1
#> @<TRIPOS>SUBSTRUCTURE
#>      1 MOL         1 GROUP
read_mol2(txt)
#> <ouroboros_molecule> acetate: C2H3O2, 7 atoms, 6 bonds
#>  symbol     x     y     z label formal_charge ghost atom_type
#>       C  0.00  0.00  0.00    C1             0 FALSE       C.3
#>       C  1.52  0.00  0.00    C2             0 FALSE       C.2
#>       O  2.15  1.09  0.00    O3             0 FALSE     O.co2
#>       O  2.15 -1.09  0.00    O4            -1 FALSE     O.co2
#>       H -0.36  1.03  0.00    H5             0 FALSE         H
#>       H -0.36 -0.51  0.89    H6             0 FALSE         H
#>       H -0.36 -0.51 -0.89    H7             0 FALSE         H
```
