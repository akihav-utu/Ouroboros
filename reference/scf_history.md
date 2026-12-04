# SCF iterations

Runs `mf$kernel()` with a `callback` that records each SCF cycle. Needs
'RPySCF'.

## Usage

``` r
scf_history(mf, ...)
```

## Arguments

- mf:

  A PySCF SCF object (not yet run, or run again).

- ...:

  Arguments of `mf$kernel()` (e.g. `dm0`).

## Value

A data frame with `cycle`, `e_tot` (Hartree), `delta_e`, `norm_gorb`
(orbital gradient norm) and `norm_ddm` (density change), with attributes
`converged` and `e_tot`.

## See also

[`plot_scf_history()`](https://akihav-utu.github.io/Ouroboros/reference/plot_scf_history.md).
