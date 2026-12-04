# Electron density at points, or on an integration grid

The electron density (total, alpha, beta or spin) of a calculation at
arbitrary points, the counterpart of
[`mep_points()`](https://akihav-utu.github.io/Ouroboros/reference/mep_points.md)
for the density. Without `points`, the density on a DFT integration grid
of the molecule, with the grid weights, so that integrals over space are
sums: `sum(g$weight * g$density)` is the number of electrons. Needs
'RPySCF'.

## Usage

``` r
density_points(
  mf,
  points = NULL,
  dm = NULL,
  spin = c("total", "alpha", "beta", "spin"),
  grid_level = 5
)
```

## Arguments

- mf:

  A converged mean-field object (or a `Mole` with `dm`).

- points:

  Data frame with `x`, `y`, `z` (Angstrom), or a 3-column matrix; `NULL`
  for an integration grid.

- dm:

  Density matrix instead of `mf`'s (e.g. a correlated density in the AO
  basis); for `spin` other than `"total"`, alpha and beta matrices (an
  array 2 x n x n).

- spin:

  `"total"`, `"alpha"`, `"beta"` or `"spin"` (alpha minus beta). For a
  restricted closed-shell result, alpha and beta are each half the total
  density and the spin density is zero.

- grid_level:

  Level of the integration grid (PySCF's `grids.level`, 0-9) when
  `points` is `NULL`.

## Value

With `points`: the density at the points (electrons/Bohr^3). Without: a
data frame with `x`, `y`, `z` (Angstrom), `weight` (Bohr^3) and
`density` (electrons/Bohr^3).

## See also

[`mep_points()`](https://akihav-utu.github.io/Ouroboros/reference/mep_points.md),
[`density_cube()`](https://akihav-utu.github.io/Ouroboros/reference/density_cube.md).
