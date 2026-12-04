# Supercell of a crystal

Repeats a crystal's cell `cells` times along its three cell vectors, as
`read_cif(cells = )` does for a CIF, but for any cell, e.g. a primitive
cell from
[`primitive_cell()`](https://akihav-utu.github.io/Ouroboros/reference/primitive_cell.md).
The `cell` attribute keeps the unit cell and gets `cells`, so
[`pyscf_cell()`](https://akihav-utu.github.io/Ouroboros/reference/pyscf_cell.md)
builds the supercell and
[`NGLVieweR_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_crystal.md)
draws the unit cell inside it.

## Usage

``` r
supercell(x, cells)
```

## Arguments

- x:

  A crystal (an `ouroboros_molecule` with a `cell` attribute and one
  cell).

- cells:

  Number of cells along the three cell vectors (recycled).

## Value

The supercell. A `molecule` column is renumbered per copy.

## See also

[`primitive_cell()`](https://akihav-utu.github.io/Ouroboros/reference/primitive_cell.md),
[`dope_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/dope_crystal.md).

## Examples

``` r
f <- system.file("extdata", "cod", "9011998.cif", package = "Ouroboros")
si16 <- supercell(primitive_cell(read_cif(f, expand = "cell")), 2)
nrow(si16)
#> [1] 16
```
