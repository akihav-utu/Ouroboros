# Point charges of a protein

`protein_charges()` gives the atoms of a protein the partial charges of
the Amber ff14SB force field, as point charges for QM/MM embedding of a
quantum chemistry region (PySCF `qmmm.mm_charge`, in 'RPySCF'
[`RPySCF::qmmm_mm_charge()`](https://rdrr.io/pkg/RPySCF/man/qmmm_add_mm_charges.html))
or for the electrostatic potential of the protein
([`addMep()`](https://akihav-utu.github.io/Ouroboros/reference/addMep.md)
with `point_charges`). The charges are read from the force field file of
'OpenMM' (Python package `openmm`, which must be installed; Ouroboros
does not include the force field).

## Usage

``` r
protein_charges(
  x,
  exclude = NULL,
  neighbours = TRUE,
  histidine = "auto",
  explicit_h = if (inherits(exclude, "ouroboros_site")) 6 else 0,
  altloc = "first"
)
```

## Arguments

- x:

  An `ouroboros_structure`, or a file path or text.

- exclude:

  Residues without charges, normally the QM region: a
  [`binding_site()`](https://akihav-utu.github.io/Ouroboros/reference/binding_site.md)
  result (its ligand, residues and the residues of methyl caps), or
  `"chain:resno"` strings.

- neighbours:

  Also exclude residues covalently bonded to the excluded ones (a point
  charge next to a hydrogen link atom would polarise the QM region
  unphysically). Each excluded residue removes its whole, nearly
  neutral, charge set.

- histidine:

  As in
  [`binding_site()`](https://akihav-utu.github.io/Ouroboros/reference/binding_site.md):
  `"auto"` (HID when ND1, but not NE2, has an oxygen acceptor within 3.2
  Angstrom), `"HIE"`, `"HID"` or `"HIP"`; a named vector sets single
  residues, e.g. `c("A:148" = "HID")`.

- explicit_h:

  Residues with a heavy atom within this distance (Angstrom) of the
  excluded
  [`binding_site()`](https://akihav-utu.github.io/Ouroboros/reference/binding_site.md)
  get hydrogens (placed as in
  [`binding_site()`](https://akihav-utu.github.io/Ouroboros/reference/binding_site.md),
  with the rotor optimisation, so polar hydrogens point to the QM region
  where they can) and all-atom charges. Hydrogen bonds to the QM region
  then act through the O-H and N-H dipoles, which the united-atom
  charges lose. `0` for united-atom charges only.

- altloc:

  Passed to
  [`structure_atoms()`](https://akihav-utu.github.io/Ouroboros/reference/structure_atoms.md).

## Value

A data frame `chain`, `resno`, `resname` (the ff14SB residue name, e.g.
`"HIE"`, `"NMET"`), `atom`, `x`, `y`, `z` (Angstrom) and `charge` (e),
with attributes `total` (sum), `excluded` (residues left out),
`uncharged` (other residues without charges) and `truncated` (residues
with missing side-chain atoms).

## Details

Far from the QM region the charges are united-atom: each heavy atom
carries the charges of its hydrogens, so the hydrogens of an X-ray
structure are not needed. Near it (`explicit_h`) hydrogens are added and
all atoms carry their own charges. Residue variants follow the same
rules as
[`binding_site()`](https://akihav-utu.github.io/Ouroboros/reference/binding_site.md):
Asp, Glu, Lys and Arg charged, His as `histidine`, Cys in disulfides as
CYX; the first residue of a chain and residues with an OXT atom get the
N- and C-terminal charges. Selenomethionine (MSE) is treated as
methionine. Other residues (ligands, modified residues, the GFP
chromophore), water and ions get no charges and are reported. Residues
with truncated side chains (common for disordered surface residues) keep
their integer charge: the charge of the missing atoms is put on the
outermost side-chain atom present.

## References

J. A. Maier, C. Martinez, K. Kasavajhala, L. Wickstrom, K. E. Hauser and
C. Simmerling, ff14SB: improving the accuracy of protein side chain and
backbone parameters from ff99SB, J. Chem. Theory Comput. 11, 3696
(2015).
[doi:10.1021/acs.jctc.5b00255](https://doi.org/10.1021/acs.jctc.5b00255)

P. Eastman et al., OpenMM 8: molecular dynamics simulation with machine
learning potentials, J. Phys. Chem. B 128, 109 (2024).
[doi:10.1021/acs.jpcb.3c06662](https://doi.org/10.1021/acs.jpcb.3c06662)

## Examples

``` r
if (FALSE) { # \dontrun{
gfp <- rcsb_structure("1EMA")
qm <- binding_site(gfp, "CRO", cutoff = 0, deprotonate = "OH")  # chromophore
mm <- protein_charges(gfp, exclude = qm)
mol <- RPySCF::gto_M(atom = as_atom(qm), charge = attr(qm, "charge"), basis = "6-31g*")
mf <- RPySCF::qmmm_mm_charge(RPySCF::dft_RKS(mol), as.matrix(mm[c("x", "y", "z")]),
                             mm$charge, unit = "Angstrom")
} # }
```
