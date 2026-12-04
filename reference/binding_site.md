# Extract a binding site for quantum chemistry

`binding_site()` cuts a ligand and the residues around it out of a
protein structure and makes it ready for a calculation: hydrogens are
added, protonation states are set, cut bonds are capped, and bond orders
and formal charges are known, so the net charge is defined. The result
is an `ouroboros_molecule` (and `ouroboros_site`); pass it to PySCF with
[`as_atom()`](https://akihav-utu.github.io/Ouroboros/reference/as_atom.md)
and `charge = attr(site, "charge")`, or show it with
[`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md),
or in the protein with
[`addBindingSite()`](https://akihav-utu.github.io/Ouroboros/reference/addBindingSite.md).

## Usage

``` r
binding_site(
  x,
  ligand = NULL,
  chain = NULL,
  resno = NULL,
  cutoff = 4.5,
  residues = NULL,
  protonation = c("pH7", "ccd"),
  histidine = "auto",
  deprotonate = NULL,
  cap = c("H", "CH3"),
  altloc = "first",
  optimise_h = TRUE
)
```

## Arguments

- x:

  An `ouroboros_structure`, or a file path or text.

- ligand:

  Residue name of the ligand (e.g. `"BTN"`). By default the largest
  non-polymer group that is not water or a common additive (glycerol,
  sulfate, ...).

- chain, resno:

  Chain and residue number of the ligand, when there are several copies
  (default: the first).

- cutoff:

  Distance (Angstrom) from the ligand within which residues are kept.

- residues:

  Further residues to keep, as `"chain:resno"`, e.g. `"B:120"`.

- protonation:

  `"pH7"` or `"ccd"`, see above.

- histidine:

  `"auto"`, `"HIE"`, `"HID"` or `"HIP"`; a named vector sets single
  residues (the others `"auto"`), e.g. `c("A:87" = "HID")`.

- deprotonate:

  Atoms to remove a hydrogen from (formal charge -1): ligand atom names
  (e.g. `"OH"`, the phenol O of the GFP chromophore CRO), or
  `"chain:resno:atom"` for residues.

- cap:

  How peptide bonds to residues that are not kept are cut: `"H"`
  (hydrogen on the cut N or C) or `"CH3"` (acetyl and N-methylamide caps
  from the neighbouring backbone), see above.

- altloc:

  Passed to
  [`structure_atoms()`](https://akihav-utu.github.io/Ouroboros/reference/structure_atoms.md).

- optimise_h:

  Turn the hydrogens of rotatable terminal groups (OH, SH, NH3+, CH3)
  about their bonds to make hydrogen bonds and avoid clashes (with the
  site and the surrounding protein).

## Value

An `ouroboros_site`, an `ouroboros_molecule` with the extra columns
`atom`, `resname`, `chain`, `resno` and `part` (`"ligand"`, `"residue"`,
`"cap"`), the ligand first. Attributes: `charge` (net charge),
`residues` (data frame of kept residues with their minimum distance to
the ligand and charge), `ligand` (`resname`, `chain`, `resno`,
`charge`), `source`, `bonds`, `cap_residues` (residues that give atoms
to methyl caps, `"chain:resno"`) and `fragments` (see
[`site_fragments()`](https://akihav-utu.github.io/Ouroboros/reference/site_fragments.md)).

## Details

How it works:

- Residues with a heavy atom within `cutoff` of a ligand heavy atom are
  kept whole (plus those in `residues`).

- Chemistry comes from the Chemical Component Dictionary
  ([`rcsb_chem_comp()`](https://akihav-utu.github.io/Ouroboros/reference/rcsb_chem_comp.md)):
  hydrogens are placed by superposing, for each hydrogen, the template
  fragment around its parent atom onto the crystal atoms; hydrogens
  already in the structure are replaced.

- Protonation (`protonation = "pH7"`): Asp, Glu, C-termini and
  carboxylic acids of the ligand are deprotonated; Lys and Arg are
  protonated; His is neutral: by default (`histidine = "auto"`) with H
  on ND1 (HID) when ND1, but not NE2, has an oxygen acceptor within 3.2
  Angstrom, else on NE2 (HIE); `"HIE"`, `"HID"` and `"HIP"` (both) set
  it. Cys in disulfides loses HG. `"ccd"` keeps the CCD forms (neutral
  acids, charged His).

- Covalent bonds between residues are found from the distances (peptide
  bonds, disulfides, ligands bonded to the protein such as the GFP
  chromophore). A bond to a residue that is not kept is replaced by a
  bond to hydrogen along it (hydrogen link atoms; C-H 1.09, N-H 1.01
  Angstrom), so cut backbone ends are NH2 and CHO groups; the template's
  leaving atoms at that position are dropped. Template atoms missing in
  the structure (a C-terminal OXT, truncated side chains) are also
  replaced by hydrogens. Chain termini are therefore neutral (NH2), and
  a C-terminus with OXT is a carboxylate.

- With `cap = "CH3"`, a peptide bond to a residue that is not kept is
  not cut: the neighbouring backbone atoms are added instead (C, O and
  CA before the cut, N and CA after it), and their CA is capped with
  hydrogens, giving acetyl and N-methylamide groups (`part = "cap"`).
  This is the usual choice for a QM region: a hydrogen on the carbonyl C
  makes an aldehyde, whose low-lying pi\* orbital can give spurious
  charge-transfer states (e.g. for the GFP chromophore).

- Hydrogens of rotatable terminal groups (OH, SH, NH3+, CH3) start at
  the template torsions and are then turned in 10-degree steps to the
  best score: a reward for hydrogen bonds from polar hydrogens to O (and
  to unprotonated N) atoms, also of the surrounding protein, and
  penalties for H...H closer than 1.9 and H...heavy atom closer than 2.3
  Angstrom (`optimise_h`). Amide and imidazole flips of Asn, Gln and His
  are not tested. For quantum chemistry a hydrogen-only optimisation is
  still advisable.

- Water, ions and other ligands are not included.

## Examples

``` r
if (FALSE) { # \dontrun{
sav <- rcsb_structure("3RY2")            # streptavidin with biotin
site <- binding_site(sav, "BTN", cutoff = 4)
site
NGLVieweR_mole(site)
NGLVieweR_structure(sav) |> addBindingSite(site)
} # }
```
