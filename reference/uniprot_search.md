# Protein structures from UniProt, the PDB and AlphaFold DB

A small client for three public services, with their own names:

## Usage

``` r
uniprot_search(
  query,
  fields = c("accession", "id", "protein_name", "gene_names", "organism_name", "length"),
  size = 10
)

uniprot_entry(accession)

uniprot_pdb(accession)

rcsb_structure(pdb_id, format = c("pdb", "cif"))

alphafold_structure(accession, format = c("pdb", "cif"))

uniprot_structure(
  accession,
  source = c("pdb", "alphafold"),
  pdb_id = NULL,
  format = c("pdb", "cif")
)
```

## Arguments

- query:

  UniProt query text (UniProt query syntax).

- fields:

  UniProt result fields.

- size:

  Maximum number of results.

- accession:

  A UniProt accession (e.g. `"P69905"`). For `uniprot_structure()`,
  search text is also accepted; the first hit of `uniprot_search()` is
  used, with a message.

- pdb_id:

  A PDB ID (e.g. `"1A3N"`).

- format:

  `"pdb"` or `"cif"` (mmCIF).

- source:

  `"pdb"` (experimental) or `"alphafold"` (predicted).

## Value

`uniprot_search()`, `uniprot_pdb()`: data frames. `uniprot_entry()`: a
`uniprot_entry` list. The structure functions: an `ouroboros_structure`,
a list with `data` (the file text), `format`, `source`, `id`,
`accession`, `title`, `chains` (chains of the UniProt protein, for PDB
entries) and `plddt` (mean pLDDT, AlphaFold).

## Details

- `uniprot_search()`: UniProtKB search (the UniProt REST API,
  <https://www.uniprot.org/help/api>), e.g.
  `"hemoglobin alpha AND organism_id:9606 AND reviewed:true"`; returns
  UniProt's columns (Entry, Entry Name, Protein names, ...).

- `uniprot_entry()`: one UniProtKB entry (name, gene, organism,
  sequence, cross-references).

- `uniprot_pdb()`: the PDB structures cross-referenced by an entry, best
  first (X-ray and EM by resolution, then NMR and others).

- `rcsb_structure()`: a PDB entry from the RCSB PDB
  (<https://files.rcsb.org>), in PDB or mmCIF format (large entries
  exist only as mmCIF).

- `alphafold_structure()`: the AlphaFold DB model of a UniProt accession
  (<https://alphafold.ebi.ac.uk>); its B-factor column holds the
  per-residue confidence pLDDT (0-100).

- `uniprot_structure()`: a structure for a UniProt accession (or search
  text): the best cross-referenced PDB entry, or the AlphaFold model.

Structures are kept as text (`ouroboros_structure`), so widgets made
from them work offline and in saved HTML. Show them with
[`NGLVieweR_structure()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_structure.md);
save them with
[`write_structure()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_structure.md).

## References

UniProt Consortium, UniProt: the Universal Protein Knowledgebase in
2025, Nucleic Acids Res. 53, D609 (2025).
[doi:10.1093/nar/gkae1010](https://doi.org/10.1093/nar/gkae1010)

H. M. Berman et al., The Protein Data Bank, Nucleic Acids Res. 28, 235
(2000). [doi:10.1093/nar/28.1.235](https://doi.org/10.1093/nar/28.1.235)

M. Varadi et al., AlphaFold Protein Structure Database in 2024:
providing structure coverage for over 214 million protein sequences,
Nucleic Acids Res. 52, D368 (2024).
[doi:10.1093/nar/gkad1011](https://doi.org/10.1093/nar/gkad1011)

## Examples

``` r
if (FALSE) { # \dontrun{
uniprot_search("hemoglobin alpha AND organism_id:9606 AND reviewed:true", size = 3)
head(uniprot_pdb("P69905"))
hb <- uniprot_structure("P69905")                       # best PDB entry
af <- uniprot_structure("P69905", source = "alphafold")  # AlphaFold model
NGLVieweR_structure(af)                                  # coloured by pLDDT
} # }
```
