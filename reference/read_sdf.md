# Read and write SDF/MOL files

`read_sdf()` reads one record of an SDF (or a MOL file) in the V2000 or
V3000 format, including bond orders, formal charges (`M CHG` lines, or
the atom block charge codes when there are none) and the data fields
(`> <NAME>`), which are kept in the attribute `properties`. This is the
format of PubChem's `SDF` output. `write_sdf()` writes a V2000 record;
bonds are guessed with
[`guess_bonds()`](https://akihav-utu.github.io/Ouroboros/reference/guess_bonds.md)
when the molecule has none (e.g. a PySCF `Mole`).

## Usage

``` r
read_sdf(x, record = 1)

write_sdf(
  x,
  file = NULL,
  title = NULL,
  properties = FALSE,
  version = c("V2000", "V3000"),
  digits = 10
)
```

## Arguments

- x:

  For `read_sdf()`: a file path or the file contents (one string or a
  character vector of lines). For `write_sdf()`: anything
  [`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
  accepts.

- record:

  Which record of a multi-record SDF to read (1-based), or `NULL` for a
  list of all records (as `read_xyz(frame = NULL)`).

- file:

  `NULL` to return the text, or a file path to write.

- title:

  Title line; defaults to the molecule's `title`.

- properties:

  Write the data fields: `TRUE` for the molecule's `properties`
  attribute (as `read_sdf()` returns it), or a named list. `FALSE` (the
  default) writes none.

- version:

  `"V2000"` (the default; coordinates with 4 decimals, at most 999
  atoms) or `"V3000"` (free format: coordinates with `digits` decimals,
  so exact symmetry is kept, and no atom limit). Coordination bonds
  (bond order 9 in V3000, e.g. CO to a metal) are written as single
  bonds in V2000, which has no such type.

- digits:

  Decimals of the coordinates in V3000 records.

## Value

`read_sdf()`: an `ouroboros_molecule`, or a list of them for
`record = NULL`. `write_sdf()`: the SDF text (invisibly when `file` is
given). A list of molecules is written as a multi-record SDF.

## See also

[`read_xyz()`](https://akihav-utu.github.io/Ouroboros/reference/read_xyz.md),
[`write_pdb()`](https://akihav-utu.github.io/Ouroboros/reference/write_pdb.md),
[`pubchem_sdf()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_cids.md).

## Examples

``` r
water <- molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
                  c(0.1173, -0.4692, -0.4692), title = "water")
sdf <- write_sdf(water)
cat(sdf)
#> water
#>   Ouroboro          3D
#> 
#>   3  2  0  0  0  0  0  0  0  0999 V2000
#>     0.0000    0.0000    0.1173 O   0  0  0  0  0  0  0  0  0  0  0  0
#>     0.0000    0.7572   -0.4692 H   0  0  0  0  0  0  0  0  0  0  0  0
#>     0.0000   -0.7572   -0.4692 H   0  0  0  0  0  0  0  0  0  0  0  0
#>   1  2  1  0
#>   1  3  1  0
#> M  END
#> $$$$
read_sdf(sdf)
#> <ouroboros_molecule> water: H2O, 3 atoms, 2 bonds
#>  symbol x       y       z label formal_charge ghost
#>       O 0  0.0000  0.1173     O             0 FALSE
#>       H 0  0.7572 -0.4692     H             0 FALSE
#>       H 0 -0.7572 -0.4692     H             0 FALSE
attr(water, "properties") <- list(NAME = "water", POINT_GROUP = "C2v")
two <- write_sdf(list(water, water), properties = TRUE)
lapply(read_sdf(two, record = NULL), attr, "properties")
#> [[1]]
#> [[1]]$NAME
#> [1] "water"
#> 
#> [[1]]$POINT_GROUP
#> [1] "C2v"
#> 
#> 
#> [[2]]
#> [[2]]$NAME
#> [1] "water"
#> 
#> [[2]]$POINT_GROUP
#> [1] "C2v"
#> 
#> 
```
