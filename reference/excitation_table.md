# Table of excited states

Describes each state of a restricted TDA, TDHF or TDDFT calculation
(PySCF `td` object after
[`kernel()`](https://rdrr.io/r/stats/kernel.html)): its energy and
oscillator strength, the dominant orbital excitation \\i \to a\\ and its
weight, the state symmetry (with `symmetry = TRUE` molecules: the
product of the irreps of the ground state, `i` and `a`, for a totally
symmetric ground state that of `i` and `a`; for D2h and its subgroups,
`NA` otherwise), and the **valence weight** of the excited electron: the
share of it in the span of a minimal basis of atomic valence orbitals
(PySCF's MINAO basis). Compact valence orbitals such as \\\pi^\*\\ have
most of their weight there, diffuse Rydberg orbitals very little; a
weight below about 0.3 marks a Rydberg state.

## Usage

``` r
excitation_table(td, valence_basis = "minao")
```

## Arguments

- td:

  A converged restricted PySCF TDA/TDHF/TDDFT object.

- valence_basis:

  Minimal basis for the valence weight (`NULL` to skip it).

## Value

A data frame with one row per state: `state`, `spin` (`"singlet"` or
`"triplet"`), `energy_Eh`, `energy_ev`, `f` (oscillator strength; `NA`
for triplets), `symmetry`, `from`, `to` (1-based orbital numbers),
`from_irrep`, `to_irrep`, `weight` (share of the dominant excitation in
the excitation vector) and `valence_weight`.

## See also

[`excitation_density()`](https://akihav-utu.github.io/Ouroboros/reference/excitation_density.md),
[`td_spectrum()`](https://akihav-utu.github.io/Ouroboros/reference/td_spectrum.md).

## Examples

``` r
if (FALSE) { # \dontrun{
mol <- RPySCF::pyscf_M(atom = "C 0 0 0; O 0 0 1.205; H 0 0.9358 -0.5801; H 0 -0.9358 -0.5801",
                       basis = "aug-cc-pvdz", symmetry = TRUE, verbose = 0L)
mf <- RPySCF::dft_RKS(mol); mf$xc <- "b3lyp"; mf$kernel()
td <- mf$TDDFT(); td$nstates <- 6L; td$kernel()
excitation_table(td)
} # }
```
