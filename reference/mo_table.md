# Orbital energies and occupations

A data frame of the orbitals of a mean-field result (or
[`molden_load()`](https://akihav-utu.github.io/Ouroboros/reference/molden_load.md)
result): one row per orbital (and spin for unrestricted results).

## Usage

``` r
mo_table(mf)
```

## Arguments

- mf:

  A PySCF mean-field object or a
  [`molden_load()`](https://akihav-utu.github.io/Ouroboros/reference/molden_load.md)
  result.

## Value

A data frame with `orbital` (R column number of `mo_coeff`), `spin`
(`"alpha"`/`"beta"`, or `"both"` for restricted results), `energy`
(Hartree), `energy_ev`, `occupation` and `label` (`"HOMO"`, `"LUMO+1"`,
... relative to each spin's HOMO and LUMO).

## See also

[`plot_mo_levels()`](https://akihav-utu.github.io/Ouroboros/reference/plot_mo_levels.md),
[`orbital_index()`](https://akihav-utu.github.io/Ouroboros/reference/orbital_index.md).
