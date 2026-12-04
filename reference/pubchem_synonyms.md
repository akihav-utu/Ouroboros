# More PubChem requests

- `pubchem_synonyms()`: names of a compound (operation `synonyms`).

- `pubchem_conformers()`: identifiers of the computed 3-D conformers of
  a compound (operation `conformers`); `pubchem_conformer_sdf()`
  downloads one of them (`conformers/{id}/SDF`).

- `pubchem_search()`: synchronous structure searches by SMILES (or
  another namespace): `fastsimilarity_2d` (Tanimoto `threshold` in
  percent), `fastsubstructure`, `fastsuperstructure` and `fastidentity`,
  with PUG REST's names.

## Usage

``` r
pubchem_synonyms(identifier, namespace = "cid")

pubchem_conformers(identifier, namespace = "cid")

pubchem_conformer_sdf(conformer, file = NULL)

pubchem_search(
  identifier,
  namespace = "smiles",
  type = c("fastsimilarity_2d", "fastsubstructure", "fastsuperstructure", "fastidentity"),
  threshold = 90,
  max_records = 20
)
```

## Arguments

- identifier:

  The compound: a CID (or several, for `namespace = "cid"`), a name,
  SMILES, InChI or InChIKey.

- namespace:

  `"cid"`, `"name"`, `"smiles"`, `"inchi"` or `"inchikey"`.

- conformer:

  A conformer identifier from `pubchem_conformers()`.

- file:

  `NULL` to return the SDF text, or a file path to write it to.

- type:

  The PUG REST search type.

- threshold:

  Similarity threshold in percent (similarity search).

- max_records:

  Maximum number of CIDs returned.

## Value

`pubchem_synonyms()`, `pubchem_conformers()`: character vectors.
`pubchem_conformer_sdf()`: SDF text. `pubchem_search()`: integer CIDs.

## Examples

``` r
if (FALSE) { # \dontrun{
head(pubchem_synonyms(2519))
ids <- pubchem_conformers(2519)
read_sdf(pubchem_conformer_sdf(ids[1]))
pubchem_search("CN1C=NC2=C1C(=O)N(C(=O)N2C)C", threshold = 95)
} # }
```
