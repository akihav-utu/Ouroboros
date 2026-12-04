# Orbital energy level diagram

Draws the orbital energies around the HOMO-LUMO gap with 'ggplot2':
occupied levels in blue, virtual ones in grey, alpha and beta side by
side for unrestricted results. Given a named list of results (e.g. HF,
PBE and B3LYP for the same molecule), the methods are drawn as
neighbouring columns and dashed lines join the same orbital (by its
position relative to the HOMO) from one column to the next. If any of
several results is unrestricted, alpha and beta are drawn as two panels
with one column per method, so that the lines join orbitals of the same
spin; a restricted result then appears in both panels.

## Usage

``` r
plot_mo_levels(
  mf,
  n = 5,
  unit = c("eV", "Hartree"),
  labels = TRUE,
  connect = TRUE,
  interactive = getOption("Ouroboros.interactive", FALSE)
)
```

## Arguments

- mf:

  A PySCF mean-field object, a
  [`molden_load()`](https://akihav-utu.github.io/Ouroboros/reference/molden_load.md)
  result, a
  [`mo_table()`](https://akihav-utu.github.io/Ouroboros/reference/mo_table.md),
  or a named list of these.

- n:

  Number of levels below the HOMO and above the LUMO to show.

- unit:

  `"eV"` or `"Hartree"`.

- labels:

  Label the levels (`HOMO`, `LUMO+1`, ...); with several columns only
  the last one is labelled.

- connect:

  Join the same orbital in neighbouring columns (several results only).

- interactive:

  Return an interactive 'plotly' version with hover texts; default
  `getOption("Ouroboros.interactive", FALSE)`.

## Value

A ggplot object (or a plotly object with `interactive = TRUE`).

## Examples

``` r
tab <- function(e, nocc) data.frame(orbital = seq_along(e), spin = "both",
  energy = e, energy_ev = e * 27.2114, occupation = rep(c(2, 0), c(nocc, length(e) - nocc)),
  label = c(paste0("HOMO-", (nocc - 1):1), "HOMO", "LUMO",
            paste0("LUMO+", 1:(length(e) - nocc - 1))))
levels <- list(HF  = tab(c(-1.35, -0.71, -0.58, -0.50, 0.14, 0.20), 4),
               PBE = tab(c(-0.91, -0.47, -0.33, -0.25, 0.01, 0.08), 4))
if (requireNamespace("ggplot2", quietly = TRUE)) plot_mo_levels(levels, unit = "Hartree")
```
