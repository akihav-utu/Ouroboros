# Special points of the Brillouin zone

The special (high-symmetry) points of the Brillouin zone of a crystal's
lattice, as used by
[`kpath()`](https://akihav-utu.github.io/Ouroboros/reference/kpath.md):
their letters (Gamma for the zone centre), where they lie on the zone,
and their coordinates. The letters follow the convention of Bouckaert,
Smoluchowski and Wigner (1936); the coordinates are those of Setyawan
and Curtarolo (2010) for the standard primitive cells.

## Usage

``` r
special_kpoints(x)
```

## Arguments

- x:

  A crystal (an `ouroboros_molecule` with a `cell` attribute) or a PySCF
  `Cell` of a recognised lattice (see
  [`kpath()`](https://akihav-utu.github.io/Ouroboros/reference/kpath.md)).

## Value

A data frame: `point` (letter; Gamma as the Greek letter), `position`
(where it lies on the zone), the fractional coordinates `f1`, `f2`, `f3`
(in units of the reciprocal vectors of the cell), the Cartesian `kx`,
`ky`, `kz` and the distance `k` from the zone centre (1/Angstrom,
including 2 pi). Attribute `lattice`.

## See also

[`kpath()`](https://akihav-utu.github.io/Ouroboros/reference/kpath.md),
[`brillouin_zone()`](https://akihav-utu.github.io/Ouroboros/reference/brillouin_zone.md),
[`NGLVieweR_brillouin_zone()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_brillouin_zone.md).

## Examples

``` r
f <- system.file("extdata", "cod", "9011998.cif", package = "Ouroboros")
special_kpoints(primitive_cell(read_cif(f, expand = "cell")))[c("point", "position", "k")]
#>   point                                           position        k
#> 1     Γ                                        zone centre 0.000000
#> 2     X        centre of a square face (along a cube axis) 1.156924
#> 3     L centre of a hexagonal face (along a body diagonal) 1.001925
#> 4     W        corner where two hexagons and a square meet 1.293480
#> 5     K             middle of an edge between two hexagons 1.227103
#> 6     U   middle of an edge between a hexagon and a square 1.227103
```
