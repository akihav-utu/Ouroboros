# Energy terms of HF and Kohn-Sham results

Splits the total energy of converged PySCF HF or Kohn-Sham (DFT) results
into the terms of the energy expression, \\E = T + V\_{ne} + J +
E\_{xc} + E\_{nuc}\\: kinetic energy, nuclear attraction, Coulomb
repulsion, exchange-correlation and nuclear repulsion. For HF,
\\E\_{xc}\\ is the exact (HF) exchange. For Kohn-Sham results it is
split into the exact-exchange part of a hybrid (\\a E_x^{HF}\\), the
density-functional exchange and the correlation, each integrated on the
calculation's own grid.

## Usage

``` r
energy_decomposition(x)
```

## Arguments

- x:

  A converged PySCF mean-field object (RHF, UHF, RKS, UKS, ...), or a
  named list of them (one row each).

## Value

A data frame with one row per result: `method`, `T`, `V_ne`, `J`,
`E_x_HF` (exact-exchange contribution: all exchange for HF, the fraction
\\a\\ for hybrids, 0 for pure functionals), `E_x_DFT`, `E_c`, `E_xc`
(their sum), `E_nuc`, `E_total` (PySCF's `e_tot`), `residual` (sum of
the terms minus `E_total`, a check; `NA` when the functional could not
be split) and `exact_exchange` (the full exact exchange energy of the
orbitals), all in Hartree.

## Details

Pure functionals are split from their libxc components; the hybrids
B3LYP (PySCF's `"b3lyp"`, VWN-RPA), PBE0 and B3PW91 from built-in
definitions. For other functionals (e.g. range-separated hybrids) only
the sum \\E\_{xc}\\ is given and the split columns are `NA`.

## See also

[`plot_energy_decomposition()`](https://akihav-utu.github.io/Ouroboros/reference/plot_energy_decomposition.md).

## Examples

``` r
if (FALSE) { # \dontrun{
mol <- RPySCF::pyscf_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
                       basis = "cc-pvdz", verbose = 0L)
hf <- RPySCF::scf_RHF(mol); hf$kernel()
ks <- RPySCF::dft_RKS(mol); ks$xc <- "pbe"; ks$kernel()
energy_decomposition(list(HF = hf, PBE = ks))
} # }
```
