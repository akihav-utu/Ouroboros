# PubChem compounds

A small client for PubChem's PUG REST interface
(<https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest>). The names follow the
PUG REST request grammar
`compound/{namespace}/{identifier}/{operation}`:

## Usage

``` r
pubchem_cids(identifier, namespace = "name")

pubchem_sdf(
  identifier,
  namespace = "cid",
  record_type = c("3d", "2d"),
  file = NULL
)

pubchem_property(
  identifier,
  properties = c("MolecularFormula", "MolecularWeight", "SMILES", "IUPACName"),
  namespace = "cid"
)

pubchem_molecule(identifier, namespace = "name", record_type = c("3d", "2d"))
```

## Arguments

- identifier:

  The compound: a CID (or several, for `namespace = "cid"`), a name,
  SMILES, InChI or InChIKey.

- namespace:

  `"cid"`, `"name"`, `"smiles"`, `"inchi"` or `"inchikey"`.

- record_type:

  `"3d"` or `"2d"` coordinates.

- file:

  `NULL` to return the SDF text, or a file path to write it to.

- properties:

  PubChem property names.

## Value

`pubchem_cids()`: an integer vector (empty when nothing matches).
`pubchem_sdf()`: SDF text (invisibly when `file` is given).
`pubchem_property()`: a data frame with a `CID` column and one column
per property. `pubchem_molecule()`: an `ouroboros_molecule` whose
`properties` attribute holds the SDF data fields.

## Details

- `pubchem_cids()`: the operation `cids` (compound identifiers, CIDs).

- `pubchem_sdf()`: the output `SDF`, with `record_type` `"3d"` (a
  computed conformer, PubChem3D) or `"2d"`.

- `pubchem_property()`: the operation `property`, e.g.
  `MolecularFormula`, `MolecularWeight`, `SMILES`, `ConnectivitySMILES`,
  `InChI`, `InChIKey`, `IUPACName`, `Charge`, `XLogP`.

- `pubchem_molecule()`: the 3-D SDF as an `ouroboros_molecule`.

Tautomers: PubChem standardises structures, and a compound may be stored
as a different tautomer than the usual one. For example, isoindigo (CID
164610) is stored as 3-(2-hydroxy-1H-indol-3-yl)indol-2-one rather than
the dione, and its 3-D conformer follows the stored form. Even a SMILES
of the wanted tautomer resolves to the same record. Check the structure,
e.g. with `pubchem_property(cid, "SMILES")`, before computing; when it
is not the wanted form, build the molecule from a SMILES with
[`smiles_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/smiles_molecule.md)
instead.

Identifiers given by `name`, `smiles` or `inchi` are sent in a POST
body, so special characters need no escaping. Requests are limited to
five per second, as PubChem asks, and retried (up to four tries) when
PubChem reports overload or a gateway error (HTTP 429, 500, 502, 503,
504). Errors from PubChem are R errors of class `pubchem_error` with the
PUG REST fault `code` (e.g. `PUGREST.NotFound`).

## See also

[`pubchem_mole()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_mole.md)
to build a PySCF `Mole`,
[`smiles_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/smiles_molecule.md),
[`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md).

## Examples

``` r
if (FALSE) { # \dontrun{
pubchem_cids("caffeine")                       # 2519
pubchem_property(2519, c("MolecularFormula", "IUPACName"))
caffeine <- pubchem_molecule("caffeine")
NGLVieweR_mole(caffeine)
write_sdf(caffeine, "caffeine.sdf")
} # }
```
