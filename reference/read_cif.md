# Crystal structures from CIF files and the Crystallography Open Database

`read_cif()` reads a small-molecule or inorganic CIF (CIF 1.1, as
written by SHELXL and served by the COD, CSD and ICSD): the unit cell,
the symmetry operators and the atom sites in fractional coordinates. It
returns an `ouroboros_molecule` with Cartesian coordinates (Angstrom;
the standard setting with **a** along x and **b** in the xy plane, as in
PDB CRYST1 records) and the cell in the attribute `cell`. Macromolecular
mmCIF files are read with
[`read_structure()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_structure.md).

## Usage

``` r
read_cif(
  x,
  block = 1,
  expand = c("molecules", "cell", "asymmetric"),
  cells = 1,
  disorder = c("first", "all"),
  tolerance = 1.2
)

cod_cif(id, file = NULL)

cod_crystal(id, ...)

cod_search(
  text = NULL,
  formula = NULL,
  elements = NULL,
  strict = FALSE,
  max = 100
)
```

## Arguments

- x:

  A file path or the CIF text.

- block:

  Data block to read: a number or the block name (after `data_`).

- expand:

  `"molecules"`, `"cell"` or `"asymmetric"` (see above).

- cells:

  Number of cells along **a**, **b**, **c** (recycled to length 3).

- disorder:

  `"first"` or `"all"` (see above).

- tolerance:

  Bond criterion for joining molecules: distance below `tolerance` times
  the sum of the covalent radii.

- id:

  A COD ID (number or string, e.g. `1516479`).

- file:

  `NULL` to return the CIF text, or a file path to write it to.

- ...:

  For `cod_crystal()`: passed to `read_cif()`.

- text:

  Free text searched in names, authors and titles, e.g. `"aspirin"`,
  `"quartz"`.

- formula:

  Hill formula with spaces, e.g. `"C9 H8 O4"`.

- elements:

  Element symbols that must all be present, e.g. `c("Si", "O")` (at most
  8).

- strict:

  With `elements`: `TRUE` for no other elements.

- max:

  Maximum number of entries returned.

## Value

`read_cif()`, `cod_crystal()`: an `ouroboros_molecule` with the
attributes `cell` (a list: `a`, `b`, `c`, `alpha`, `beta`, `gamma`,
`volume`, `vectors` (rows **a**, **b**, **c** in Angstrom),
`spacegroup`, `spacegroup_number`, `hall`, `symops`, `expand`, `cells`,
`network` (`TRUE` when extended networks were found, `NA` when not
tested), `molecules_per_cell`) and `properties` (formula, names, COD ID,
DOI, temperature). `cod_cif()`: the CIF text (invisibly when `file` is
given). `cod_search()`: a data frame.

## Details

`expand` chooses what is returned:

- `"molecules"` (default): the symmetry operators are applied and every
  molecule with its centre in the unit cell is returned whole, i.e.
  molecules cut by the cell faces are joined again (through a periodic
  bond graph, bonds by covalent radii times `tolerance`). The column
  `molecule` numbers them. Atoms that form an extended network (salts,
  minerals, metals, frameworks) have no discrete molecules; they are
  returned as in `"cell"` with a message.

- `"cell"`: all atoms in the unit cell (fractional coordinates in \[0,
  1)).

- `"asymmetric"`: the atom sites as listed in the file.

`cells` repeats the result along **a**, **b** and **c** (e.g.
`c(2, 2, 2)`), which gives packing pictures and supercells.

Symmetry operators are taken from `_space_group_symop_operation_xyz` or
`_symmetry_equiv_pos_as_xyz`. When a file has none (only the space-group
symbol), they are generated from the Hall symbol, or else the
Hermann-Mauguin symbol, with the Python package 'spglib' (optional;
`pip install spglib` in the Python used by reticulate).

Disorder: with `disorder = "first"` only the first disorder group (the
lowest `_atom_site_disorder_group`, and atoms without one) is kept;
`"all"` keeps every site. Partial occupancies are kept in the column
`occupancy` when any is below 1. Dummy atoms
(`_atom_site_calc_flag dum`) are dropped.

The result has no bond table: viewers and
[`write_sdf()`](https://akihav-utu.github.io/Ouroboros/reference/read_sdf.md)
guess bonds from distances, and
[`molecule_inchi()`](https://akihav-utu.github.io/Ouroboros/reference/inchi_molecule.md)
assigns bond orders from the coordinates. Use
[`molecule_fragments()`](https://akihav-utu.github.io/Ouroboros/reference/molecule_fragments.md)
to split it into molecules.

`cod_cif()` downloads a CIF from the COD
(<https://www.crystallography.net/cod/>) by its 7-digit COD ID,
`cod_crystal()` reads it with `read_cif()`, and `cod_search()` searches
the COD (by text, formula or elements) and returns a data frame of
entries.

## References

Grazulis, S., Chateigner, D., Downs, R. T., Yokochi, A. F. T., Quiros,
M., Lutterotti, L., Manakova, E., Butkus, J., Moeck, P. and Le Bail, A.
(2009). Crystallography Open Database - an open-access collection of
crystal structures. *J. Appl. Cryst.* 42, 726-729.
[doi:10.1107/S0021889809016690](https://doi.org/10.1107/S0021889809016690)

Togo, A., Shinohara, K. and Tanaka, I. (2024). Spglib: a software
library for crystal symmetry search. *Sci. Technol. Adv. Mater.:
Methods* 4, 2384822.
[doi:10.1080/27660400.2024.2384822](https://doi.org/10.1080/27660400.2024.2384822)

## See also

[`NGLVieweR_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_crystal.md),
[`pyscf_cell()`](https://akihav-utu.github.io/Ouroboros/reference/pyscf_cell.md),
[`read_structure()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_structure.md),
[`molecule_fragments()`](https://akihav-utu.github.io/Ouroboros/reference/molecule_fragments.md).

## Examples

``` r
f <- system.file("extdata", "cod", "2100348.cif", package = "Ouroboros")
bz <- read_cif(f)                       # benzene, Pbca, 4 molecules
bz
#> <ouroboros_molecule> benzene (COD 2100348): C24H24, 48 atoms, no bonds
#>  symbol          x        y          z label formal_charge ghost molecule
#>       C -0.3913119  1.31100  0.0648736    C1             0 FALSE        1
#>       H -0.6193950  2.26320  0.2273920    H1             0 FALSE        1
#>       C  0.6121080  0.85008  0.9182624    C2             0 FALSE        1
#>       H  1.0201800  1.43520  1.4646720    H2             0 FALSE        1
#>       C  0.9786441 -0.47932  0.8259680    C3             0 FALSE        1
#>       H  1.6031400 -0.73600  1.3643520    H3             0 FALSE        1
#>       C  0.3913119 -1.31100 -0.0648736    C1             0 FALSE        1
#>       H  0.6193950 -2.26320 -0.2273920    H1             0 FALSE        1
#>       C -0.6121080 -0.85008 -0.9182624    C2             0 FALSE        1
#>       H -1.0201800 -1.43520 -1.4646720    H2             0 FALSE        1
#>       C -0.9786441  0.47932 -0.8259680    C3             0 FALSE        1
#>       H -1.6031400  0.73600 -1.3643520    H3             0 FALSE        1
#>       C  4.0348119 -1.31100  3.4088736    C1             0 FALSE        2
#>       H  4.2628950 -2.26320  3.5713920    H1             0 FALSE        2
#>       C  3.0313920 -0.85008  4.2622624    C2             0 FALSE        2
#>       H  2.6233200 -1.43520  4.8086720    H2             0 FALSE        2
#>       C  2.6648559  0.47932  4.1699680    C3             0 FALSE        2
#>       H  2.0403600  0.73600  4.7083520    H3             0 FALSE        2
#>       C  3.2521881  1.31100  3.2791264    C1             0 FALSE        2
#>       H  3.0241050  2.26320  3.1166080    H1             0 FALSE        2
#> ... (28 more atoms)
attr(bz, "cell")[c("a", "b", "c", "spacegroup")]
#> $a
#> [1] 7.287
#> 
#> $b
#> [1] 9.2
#> 
#> $c
#> [1] 6.688
#> 
#> $spacegroup
#> [1] "P b c a"
#> 
table(bz$molecule)
#> 
#>  1  2  3  4 
#> 12 12 12 12 
nrow(read_cif(f, expand = "asymmetric"))  # half a molecule
#> [1] 6
if (FALSE) { # \dontrun{
cod_search(text = "aspirin")[, c("file", "formula", "sg", "year")]
asp <- cod_crystal(1516479)
NGLVieweR_crystal(asp)
} # }
```
