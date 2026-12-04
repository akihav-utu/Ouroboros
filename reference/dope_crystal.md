# Substitutional dopants in a crystal

Replaces atoms of a crystal (usually a supercell) by dopant atoms, e.g.
phosphorus (n-type) or boron (p-type) in silicon. By default one host
atom, the one nearest the centre of the (super)cell, is replaced, so the
dopant is in the middle of the picture. One dopant in a 2 x 2 x 2
supercell of silicon (64 atoms) is 1.6 at.%, about 8e20 dopants per
cm^3, i.e. very heavy (degenerate) doping; larger supercells give lower
concentrations.

## Usage

``` r
dope_crystal(x, dopant, sites = NULL, host = NULL)
```

## Arguments

- x:

  A crystal from
  [`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md)
  (with `cells` for a supercell).

- dopant:

  Element symbol of the dopant (recycled over `sites`).

- sites:

  Rows of the atoms to replace. `NULL`: one atom of `host` (or of any
  element) nearest the centre of the (super)cell.

- host:

  Element symbol of the atoms that may be replaced (`NULL`: any).

## Value

The crystal with the dopants. The `properties` attribute gets `dopants`
(a data frame of row, host and dopant), the formula and the title are
updated.
[`NGLVieweR_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_crystal.md)
shows the dopants as larger spheres.

## See also

[`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md),
[`NGLVieweR_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_crystal.md),
[`primitive_cell()`](https://akihav-utu.github.io/Ouroboros/reference/primitive_cell.md).

## Examples

``` r
f <- system.file("extdata", "cod", "9011997.cif", package = "Ouroboros")
bn <- dope_crystal(read_cif(f, expand = "cell", cells = c(2, 2, 2)), "B")
table(bn$symbol)
#> 
#>  B  C 
#>  1 63 
```
