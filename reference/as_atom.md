# PySCF `atom` input from a molecule

Formats a molecule as the `atom` string of PySCF's `gto.M()` / 'RPySCF'
[`gto_M()`](https://rdrr.io/pkg/RPySCF/man/gto_M.html):
`"O 0.000000 0.000000 0.117300; H ..."`, in Angstrom (PySCF's default
`unit`).

## Usage

``` r
as_atom(x, digits = 6, use_label = FALSE)
```

## Arguments

- x:

  Anything
  [`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
  accepts.

- digits:

  Decimal places of the coordinates.

- use_label:

  Write `label` instead of `symbol` (ghost atoms are written `"X-H"`
  either way).

## Value

A character string.
