# Spectroscopic constants of a diatomic potential energy curve

The minimum of a scanned curve E(R): the bond length R_e and energy
E_min from a cubic spline through the points (or from a polynomial fit),
the dissociation energy D_e = E_inf - E_min when the dissociation limit
is given, and the harmonic frequency omega_e from the curvature at the
minimum when the masses are given.

## Usage

``` r
diatomic_constants(
  R,
  E,
  masses = NULL,
  E_inf = NULL,
  fit = c("spline", "polynomial"),
  npoints = 7,
  degree = 4
)
```

## Arguments

- R:

  Bond lengths (Angstrom).

- E:

  Energies (Hartree), one per bond length.

- masses:

  Optional masses of the two atoms (atomic mass units), for the harmonic
  frequency.

- E_inf:

  Optional energy of the separated atoms (Hartree), for D_e.

- fit:

  `"spline"` (default): R_e and E_min from a cubic spline through all
  points; or `"polynomial"`: from a polynomial of degree `degree` fitted
  to the `npoints` points nearest the lowest one (for points computed
  close around the minimum).

- npoints, degree:

  Number of points around the lowest one and degree of the polynomial
  used for the curvature (and with `fit = "polynomial"` for the
  minimum).

## Value

A named numeric vector: `R_e` (Angstrom), `E_min` (Hartree), and when
available `D_e` (Hartree), `k` (force constant, Hartree/Bohr^2) and
`omega_e` (cm^-1).

## See also

[`plot_scan()`](https://akihav-utu.github.io/Ouroboros/reference/plot_scan.md).

## Examples

``` r
R <- seq(0.9, 1.5, by = 0.05)
E <- 0.18 * (1 - exp(-2.2 * (R - 1.128)))^2 - 113.3
diatomic_constants(R, E, masses = c(12, 15.995), E_inf = -113.12)
#>          R_e        E_min          D_e            k      omega_e 
#>    1.1279945 -113.3000008    0.1800008    0.4899645 1374.1814936 
```
