# A PySCF molecule from PubChem

Downloads the 3-D structure of a compound from PubChem
([`pubchem_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_cids.md))
and builds a PySCF `Mole` with 'RPySCF”s
[`gto_M()`](https://rdrr.io/pkg/RPySCF/man/gto_M.html). The total charge
is taken from the formal charges in the SDF unless `charge` is given.
`spin` (the number of unpaired electrons, PySCF's `2S`) keeps PySCF's
default of 0, so radicals need `spin = 1`.

## Usage

``` r
pubchem_mole(
  identifier,
  namespace = "name",
  basis = "sto-3g",
  charge = NULL,
  record_type = c("3d", "2d"),
  ...
)
```

## Arguments

- identifier:

  The compound: a CID (or several, for `namespace = "cid"`), a name,
  SMILES, InChI or InChIKey.

- namespace:

  `"cid"`, `"name"`, `"smiles"`, `"inchi"` or `"inchikey"`.

- basis:

  Basis set, passed to
  [`gto_M()`](https://rdrr.io/pkg/RPySCF/man/gto_M.html).

- charge:

  Total charge; `NULL` for the sum of the formal charges.

- record_type:

  `"3d"` or `"2d"` coordinates.

- ...:

  Further arguments of
  [`gto_M()`](https://rdrr.io/pkg/RPySCF/man/gto_M.html) (e.g. `spin`,
  `verbose`).

## Value

A PySCF `Mole`.

## Examples

``` r
if (FALSE) { # \dontrun{
mol <- pubchem_mole("water", basis = "cc-pvdz", verbose = 0)
mf <- RPySCF::scf_RHF(mol)
mf$kernel()
} # }
```
