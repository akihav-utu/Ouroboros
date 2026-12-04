# Molecules from SMILES with RDKit

Builds a 3-D structure from a SMILES string with RDKit (via
'reticulate'): hydrogens are added (`AddHs`), coordinates are embedded
with ETKDG (`EmbedMolecule`, seeded so results are reproducible) and
cleaned up with the MMFF94 force field (`MMFFOptimizeMolecule`), or UFF
when MMFF has no parameters for the molecule.

## Usage

``` r
smiles_molecule(
  smiles,
  seed = 42,
  forcefield = c("MMFF", "UFF", "none"),
  max_iters = 2000,
  title = smiles
)
```

## Arguments

- smiles:

  A SMILES string.

- seed:

  Random seed of the embedding.

- forcefield:

  `"MMFF"`, `"UFF"` or `"none"` (embedded coordinates only).

- max_iters:

  Maximum force-field iterations.

- title:

  Title of the molecule; defaults to the SMILES.

## Value

An `ouroboros_molecule` with bond orders and formal charges from RDKit;
the attribute `properties` holds `smiles`, `inchi`, `inchikey`,
`forcefield` and the CIP labels of stereo double bonds and centres
(`cip`).

## Details

Use it when the tautomer, charge state or E/Z isomer matters: PubChem
standardises tautomers, so
[`pubchem_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_cids.md)
can return a different tautomer than the one wanted (e.g. isoindigo).
The SMILES fixes the structure, e.g.
`"O=C1Nc2ccccc2/C1=C1\\C(=O)Nc2ccccc21"` for (E)-isoindigo. A
force-field geometry is a starting point; optimise it with PySCF
([`geomopt_trajectory()`](https://akihav-utu.github.io/Ouroboros/reference/geomopt_trajectory.md))
before computing properties.

Needs the Python package `rdkit` in the Python used by reticulate:
`reticulate::py_require("rdkit")` with reticulate's managed environment,
otherwise `pip install rdkit` (or `conda install -c conda-forge rdkit`)
in your own Python, then restart R.

## See also

[`inchi_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/inchi_molecule.md),
[`molecule_inchi()`](https://akihav-utu.github.io/Ouroboros/reference/inchi_molecule.md),
[`pubchem_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_cids.md),
[`as_atom()`](https://akihav-utu.github.io/Ouroboros/reference/as_atom.md).

## Examples

``` r
if (FALSE) { # \dontrun{
iso <- smiles_molecule("O=C1Nc2ccccc2/C1=C1\\C(=O)Nc2ccccc21",
                       title = "(E)-isoindigo")
attr(iso, "properties")$cip     # "E"
NGLVieweR_mole(iso)
} # }
```
