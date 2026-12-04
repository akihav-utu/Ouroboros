# Complete-basis-set extrapolation

Extrapolates energies computed with a series of correlation-consistent
basis sets (cardinal numbers X = 2, 3, 4, ... for DZ, TZ, QZ, ...) to
the basis-set limit.

## Usage

``` r
cbs_extrapolate(E, X, type = c("correlation", "hf"), alpha = 3)
```

## Arguments

- E:

  Energies, one per cardinal number; or a matrix with one row per
  quantity (e.g. per method) and one column per cardinal number.

- X:

  Cardinal numbers of the basis sets (e.g. `c(3, 4)`).

- type:

  `"correlation"` or `"hf"`.

- alpha:

  Exponent of the two-point formula.

## Value

The extrapolated value(s).

## Details

- `"correlation"`: the two-point formula for correlation energies, E(X)
  = E_CBS + A X^-alpha (Helgaker et al. 1997, alpha = 3), from the last
  two values.

- `"hf"`: the three-point exponential formula for Hartree-Fock energies,
  E(X) = E_CBS + B exp(-c X), from three consecutive cardinal numbers:
  E_CBS = (E1 E3 - E2^2) / (E1 + E3 - 2 E2).

## Examples

``` r
cbs_extrapolate(c(-0.2758, -0.2932), X = c(3, 4))            # correlation
#> [1] -0.3058973
cbs_extrapolate(c(-76.0571, -76.0647, -76.0670), X = 3:5, type = "hf")
#> [1] -76.068
```
