# k-point paths through the Brillouin zone

A path of k-points along lines between special points of the Brillouin
zone, for band structures
([`band_structure()`](https://akihav-utu.github.io/Ouroboros/reference/band_structure.md)).
The lattice is found from the cell vectors: face-centred cubic and
body-centred cubic in their primitive cells (as from
[`primitive_cell()`](https://akihav-utu.github.io/Ouroboros/reference/primitive_cell.md):
all angles 60 or 109.47 degrees), simple cubic, and hexagonal (gamma =
120 degrees). The special points and default paths follow Setyawan and
Curtarolo (2010): fcc L-G-X-W-K-G, bcc G-H-N-G-P-H, cubic G-X-M-G-R-X,
hexagonal G-M-K-G-A-L-H-A, where G is the zone centre (Gamma).

## Usage

``` r
kpath(x, path = NULL, npoints = 100, points = NULL)
```

## Arguments

- x:

  A crystal (an `ouroboros_molecule` with a `cell` attribute) or a PySCF
  `Cell`.

- path:

  Special points in order, e.g. `c("L", "G", "X")`; `"|"` starts a new
  piece of the path (a jump). `NULL`: the default path of the lattice.

- npoints:

  Approximate number of k-points; they are spread over the segments in
  proportion to their lengths.

- points:

  Own special points: a named list of fractional coordinates (in units
  of the reciprocal vectors of the cell), for other lattices or other
  points; used together with `path`.

## Value

A data frame with one row per k-point: `distance` along the path
(1/Angstrom, including the factor 2 pi), the fractional coordinates
`f1`, `f2`, `f3`, the Cartesian `kx`, `ky`, `kz` (1/Angstrom), and
`segment`. Attributes: `ticks` (label and distance of the special
points; a jump gives a label such as "U\|K"), `lattice`.

## See also

[`band_structure()`](https://akihav-utu.github.io/Ouroboros/reference/band_structure.md),
[`primitive_cell()`](https://akihav-utu.github.io/Ouroboros/reference/primitive_cell.md).

## Examples

``` r
f <- system.file("extdata", "cod", "9011998.cif", package = "Ouroboros")
si <- primitive_cell(read_cif(f, expand = "cell"))
p <- kpath(si, npoints = 60)
attr(p, "ticks")
#>   label distance
#> 1     L 0.000000
#> 2     Γ 1.001925
#> 3     X 2.158849
#> 4     W 2.737311
#> 5     K 3.146346
#> 6     Γ 4.373449
```
