# Molden files with PySCF

Wrappers of `pyscf.tools.molden.from_scf` and `.from_mo`, with PySCF's
argument names and defaults. Molden files hold the geometry, basis set
and orbitals, and are read by many viewers (Jmol, Avogadro, IboView,
...).

## Usage

``` r
molden_from_scf(mf, filename, ignore_h = TRUE)

molden_from_mo(
  mol,
  filename,
  mo_coeff,
  spin = "Alpha",
  symm = NULL,
  ene = NULL,
  occ = NULL,
  ignore_h = TRUE
)
```

## Arguments

- mf:

  A PySCF SCF object.

- filename:

  Path of the molden file.

- ignore_h:

  Passed to PySCF (drop high angular momentum functions that molden
  cannot represent).

- mol:

  A PySCF `Mole`.

- mo_coeff:

  Orbital coefficients (AO x MO matrix).

- spin:

  `"Alpha"` or `"Beta"`, written to the file.

- symm, ene, occ:

  Optional orbital symmetry labels, energies and occupations.

## Value

`filename`, invisibly.
