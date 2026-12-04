# Least-squares fit of a Slater function by Gaussians (STO-nG)

Fits a Slater-type function with `n_gauss` Gaussian primitives by least
squares, as Hehre, Stewart and Pople did for the STO-nG basis sets (J.
Chem. Phys. 51, 2657 (1969)). The fitted error is \$\$\varepsilon =
\int_0^\infty (R\_{STO}(r) - R\_{GTO}(r))^2 r^2 dr = 2 - 2 S,\$\$ where
\\S\\ is the overlap of the two normalised functions. For fixed
exponents the best coefficients follow from linear algebra (\\c \propto
A^{-1} b\\, with \\A\\ the primitive overlap matrix and \\b\\ the
primitive-STO overlaps), so only the exponents are optimised.

## Usage

``` r
sto_fit(n_gauss, zeta = 1, n = 1, l = n - 1, start = NULL)
```

## Arguments

- n_gauss:

  Number of Gaussian primitives.

- zeta:

  Slater exponent (bohr^-1).

- n:

  Principal quantum number of the Slater function.

- l:

  Angular momentum (or several, fitted with shared exponents); default
  `n - 1` for `n` = 1 and 2 means 1s and 2p; use `l = 0` with `n = 2`
  for 2s.

- start:

  Optional starting exponents (for `zeta = 1`).

## Value

An object of class `sto_fit`: a list with `exponents`, `coefficients`
(matrix, one column per `l`), `error` and `overlap` (per `l`), `zeta`,
`n`, `l`, the radial functions `sto` and `gto` (lists per `l`), and
`basis`, the fitted shells in PySCF's format (for
`gto_M(basis = list(H = fit$basis))`).

## Details

Several angular momenta `l` with one Slater exponent can be fitted with
shared Gaussian exponents (the sum of their errors is minimised), which
is how the STO-nG "sp shells" are built:
`sto_fit(3, n = 2, l = c(0, 1))`.

The fit is done for \\\zeta = 1\\ and then scaled: a Gaussian fit to
\\e^{-\zeta r}\\ has exponents \\\zeta^2 \alpha\\ and the same
coefficients.

## Examples

``` r
fit <- sto_fit(3)          # STO-3G 1s for zeta = 1
fit$exponents              # 2.2277 0.4058 0.1098 (Hehre et al. 1969)
#> [1] 2.2276603 0.4057711 0.1098175
sto_fit(3, zeta = 1.24)$exponents
#> [1] 3.4252505 0.6239137 0.1688554
```
