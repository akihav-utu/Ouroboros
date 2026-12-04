# The first Brillouin zone of a crystal

The first Brillouin zone (the Wigner-Seitz cell of the reciprocal
lattice) of a crystal's cell: its vertices, edges and faces in
reciprocal space (1/Angstrom, including the factor 2 pi), from the
planes that bisect the reciprocal lattice vectors to the nearest
neighbours.

## Usage

``` r
brillouin_zone(x)
```

## Arguments

- x:

  A crystal (an `ouroboros_molecule` with a `cell` attribute) or a PySCF
  `Cell`.

## Value

A list: `vertices` (matrix, one row per vertex), `edges` (two columns of
vertex rows), `faces` (list of vertex rows in order around each face),
`reciprocal` (the reciprocal vectors, rows) and `lattice`.

## See also

[`NGLVieweR_brillouin_zone()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_brillouin_zone.md),
[`kpath()`](https://akihav-utu.github.io/Ouroboros/reference/kpath.md).

## Examples

``` r
f <- system.file("extdata", "cod", "9011998.cif", package = "Ouroboros")
bz <- brillouin_zone(primitive_cell(read_cif(f, expand = "cell")))
c(vertices = nrow(bz$vertices), edges = nrow(bz$edges), faces = length(bz$faces))
#> vertices    edges    faces 
#>       24       36       14 
```
