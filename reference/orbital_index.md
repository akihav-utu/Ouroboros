# Orbital numbers from names

Translates `"HOMO"`, `"LUMO"`, `"HOMO-1"`, `"LUMO+2"`, ... to the column
of `mf$mo_coeff` (an R column number, i.e. PySCF's 0-based orbital index

- 1), using `mf$mo_occ`. For unrestricted results (`UHF`, `UKS`), `spin`
  selects the alpha or beta orbitals; for restricted open-shell results
  (`ROHF`, `ROKS`) the beta HOMO is the highest doubly occupied orbital.
  Numbers are returned unchanged.

## Usage

``` r
orbital_index(mf, orbital = "HOMO", spin = c("alpha", "beta"))
```

## Arguments

- mf:

  A PySCF mean-field object (or any object with `mo_occ`).

- orbital:

  An orbital name or an R column number.

- spin:

  `"alpha"` or `"beta"`.

## Value

An integer: the R column number of the orbital.

## Examples

``` r
if (FALSE) { # \dontrun{
mf <- RPySCF::scf_RHF(RPySCF::gto_M(atom = "H 0 0 0; F 0 0 0.92",
                                    basis = "sto-3g", verbose = 0))
mf$kernel()
orbital_index(mf, "HOMO")   # 5
orbital_index(mf, "LUMO")   # 6
} # }
```
