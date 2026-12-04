# Equation of state: equilibrium volume and bulk modulus

Fits the third-order Birch-Murnaghan equation of state to energies at
several cell volumes, \$\$E(V) = E_0 + \frac{9 V_0 B_0}{16} \left\\ x^3
B_0' + x^2 \left\[6 - 4 \left(\frac{V_0}{V}\right)^{2/3}\right\]
\right\\, \quad x = \left(\frac{V_0}{V}\right)^{2/3} - 1.\$\$ The
equation is a cubic polynomial in \\V^{-2/3}\\, so the fit is a linear
least-squares fit; \\V_0\\ is where its derivative vanishes, \\B_0 =
V\\d^2E/dV^2\\ there, and \\B_0' = dB/dP\\.

## Usage

``` r
eos_fit(volume, energy, atoms = 1)
```

## Arguments

- volume:

  Cell volumes (Angstrom^3), at least 4, best 6-9 around the minimum
  (within about +-10 %).

- energy:

  Energies per cell (Eh).

- atoms:

  Atoms per cell, for the per-atom values.

## Value

An `ouroboros_eos` object: a list with `V0` (Angstrom^3 per cell), `E0`
(Eh per cell), `B0` (GPa), `B0_prime`, `atoms`, `data` (the points),
`coefficients` (of the polynomial in \\V^{-2/3}\\) and `rms` (fit
residual, Eh); `predict(fit, volume)` gives energies.

## See also

[`plot_eos()`](https://akihav-utu.github.io/Ouroboros/reference/plot_eos.md).

## Examples

``` r
# Birch-Murnaghan points with V0 = 40, B0 = 0.06 Eh/A^3, B0' = 4
V <- seq(36, 44, by = 1)
x <- (40 / V)^(2/3) - 1
E <- -7.9 + 9 * 40 * 0.06 / 16 * (x^3 * 4 + x^2 * (6 - 4 * (40 / V)^(2/3)))
eos_fit(V, E, atoms = 2)
#> <ouroboros_eos> Birch-Murnaghan fit to 9 points
#>   V0 = 40.0000 A^3 per cell (20.0000 per atom), E0 = -7.900000 Eh per cell
#>   B0 = 261.6 GPa, B0' = 4.00, rms residual 1.8e-15 Eh
```
