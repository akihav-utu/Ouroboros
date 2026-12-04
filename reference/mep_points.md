# Electrostatic potential at points

The molecular electrostatic potential (nuclei and electrons, atomic
units) at arbitrary points, computed as `pyscf.tools.cubegen.mep` does
(3-centre integrals with point charges), in blocks of points. Ghost
atoms have no nuclear charge, so a part computed in a complex's basis
gives the potential of that part alone. Needs 'RPySCF'.

## Usage

``` r
mep_points(mf, points, dm = NULL)
```

## Arguments

- mf:

  A converged mean-field object (or a `Mole` with `dm`).

- points:

  Data frame with `x`, `y`, `z` (Angstrom), or a 3-column matrix.

- dm:

  Density matrix instead of `mf`'s.

## Value

The potential at the points (Hartree per unit charge).
