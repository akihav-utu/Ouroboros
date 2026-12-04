# Primitive cell of a centred crystal

Reduces the conventional cell of a centred lattice (F, I, A, B, C, or R
in hexagonal axes) to a primitive cell: one lattice point, a quarter of
the atoms of an F cell, half of an I or C cell, a third of an R cell. A
primitive (P) cell is returned unchanged. Periodic calculations need
fewer atoms in the primitive cell (e.g. 2 instead of 8 for diamond or
silicon, 1 instead of 4 for gold), with the same k-point density from a
finer k-point mesh.

## Usage

``` r
primitive_cell(x, tolerance = 0.01)
```

## Arguments

- x:

  A crystal from
  [`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md)
  with `expand = "cell"` (or `"molecules"`) and one cell (`cells = 1`).

- tolerance:

  Distance (Angstrom) below which two atoms are the same.

## Value

The crystal in its primitive cell (an `ouroboros_molecule` with a `cell`
attribute). The `molecule` column is dropped, since molecules can be cut
by the primitive cell.

## Details

The primitive vectors are the usual ones (F: (b+c)/2, (a+c)/2, (a+b)/2;
I: (-a+b+c)/2, (a-b+c)/2, (a+b-c)/2; C: (a-b)/2, (a+b)/2, c; R obverse:
(2a+b+c)/3, (-a+b+c)/3, (-a-2b+c)/3). The atoms are put into the new
cell and copies closer than `tolerance` are merged. The result is turned
into the PDB orientation (a along x, b in the xy plane), as from
[`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md).
The `cell` attribute keeps the space group symbol and gets
`primitive = TRUE`; its symmetry operators are no longer those of the
symbol, so `symops` is just `"x,y,z"`.

## See also

[`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md),
[`pyscf_cell()`](https://akihav-utu.github.io/Ouroboros/reference/pyscf_cell.md),
[`dope_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/dope_crystal.md).

## Examples

``` r
f <- system.file("extdata", "cod", "9011997.cif", package = "Ouroboros")
d <- primitive_cell(read_cif(f, expand = "cell"))   # diamond: 8 -> 2 atoms
nrow(d)
#> [1] 2
attr(d, "cell")[c("a", "b", "c", "alpha", "beta", "gamma")]
#> $a
#> [1] 2.52224
#> 
#> $b
#> [1] 2.52224
#> 
#> $c
#> [1] 2.52224
#> 
#> $alpha
#> [1] 60
#> 
#> $beta
#> [1] 60
#> 
#> $gamma
#> [1] 60
#> 
```
