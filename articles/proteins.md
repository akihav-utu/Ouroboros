# Proteins: dynamics, comparison, binding sites and a ligand in its pocket

The companion pages treat small molecules. A protein has thousands of
atoms: too many for quantum chemistry as a whole, but its structure, its
motions and the pocket where a ligand binds can still be studied with
simple models, and a small part of it, the ligand, with DFT in the field
of the rest. This page follows one protein through these steps:
**streptavidin**, a bacterial protein that binds the vitamin **biotin**
more strongly than almost any other non-covalent pair (dissociation
constant about 10⁻¹⁴ M).

1.  [Finding and downloading structures](#sec-import): UniProt, the RCSB
    PDB and the AlphaFold DB.
2.  [Motions from an elastic network](#sec-anm): which parts of the
    protein move most, compared with the crystallographic B-factors.
3.  [Experiment and prediction](#sec-compare): the crystal structure and
    the AlphaFold model superposed.
4.  [The binding site](#sec-site): the residues around biotin, with
    hydrogens added and the cut bonds capped, ready for quantum
    chemistry.
5.  [The protein as point charges](#sec-charges): a force field’s atomic
    charges for everything outside the site.
6.  [Biotin in its pocket](#sec-qm): DFT on biotin in vacuum and in the
    field of the protein: orbital energies, the electrostatic potential,
    and why the pocket suits an anion.
7.  [Further steps](#sec-next): interaction energies per residue,
    chromophores and excited states.

The 3D views are NGLVieweR widgets: drag to rotate, scroll to zoom; in
the galleries, click a picture to load that view. The graphs are plotly:
hover for values, drag to zoom, double-click to reset. R code is shown
in blue-edged blocks, its printed output in yellow-edged blocks. Terms
with a dotted underline show a short explanation when the mouse rests on
them.

Units: distances in Ångström (Å), B-factors in Å², orbital energies in
eV, electrostatic potentials in atomic units (1 a.u. = 27.211 V) or in
volts.

``` r

library(RPySCF)      # PySCF from R
library(Ouroboros)   # structures, sites, charges, viewers and plots
library(plotly)

# Ouroboros plot functions return ggplot2 figures for papers; here, on a
# web page, they return interactive plotly versions instead
options(Ouroboros.interactive = TRUE)

hartree_ev <- 27.211386246           # eV per Eh

# Download a structure; without a network connection, read the copy that
# comes with Ouroboros instead
get_structure <- function(download, file) {
  tryCatch(download, error = function(e) {
    message("Download failed (", conditionMessage(e), "); using the copy in the package.")
    read_structure(system.file("extdata", "proteins", file, package = "Ouroboros"))
  })
}
```

## 1 Finding and downloading structures

**UniProt** collects what is known about each protein sequence.
[`uniprot_search()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md)
finds entries by name; the first hit for streptavidin is the protein of
*Streptomyces avidinii*, accession P22629.

``` r

hits <- tryCatch(uniprot_search("streptavidin", size = 3), error = function(e) NULL)
hits
```

       Entry Entry Name            Protein names Gene Names                Organism
    1 P22629  SAV_STRAV             Streptavidin              Streptomyces avidinii
    2 P56732 AVR2_CHICK Avidin-related protein 2       AVR2 Gallus gallus (Chicken)
    3 P02701 AVID_CHICK                   Avidin        AVD Gallus gallus (Chicken)
      Length
    1    183
    2    150
    3    152

``` r

entry <- tryCatch(uniprot_entry("P22629"), error = function(e) NULL)
entry
```

    <uniprot_entry> P22629 (SAV_STRAV): Streptavidin
      ; Streptomyces avidinii; 183 residues; 315 PDB entries

The UniProt entry lists the experimental structures in the **Protein
Data Bank**
([`uniprot_pdb()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md)):
315 of them for streptavidin, most with biotin or an engineered ligand
bound. [Table 1.1](#tbl-pdb) shows those with the highest resolution.

``` r

if (is.null(entry)) {
  knitr::kable(data.frame(note = "UniProt could not be reached"))
} else {
  pdb <- uniprot_pdb(entry)
  pdb <- pdb[pdb$method == "X-ray" & is.finite(pdb$resolution), ]
  knitr::kable(head(pdb[order(pdb$resolution), ], 6), row.names = FALSE,
               col.names = c("PDB ID", "method", "resolution (Å)", "chains"))
}
```

| PDB ID | method | resolution (Å) | chains |
|:-------|:-------|---------------:|:-------|
| 2F01   | X-ray  |           0.85 | A, B   |
| 9PUA   | X-ray  |           0.94 | J, L   |
| 3RY2   | X-ray  |           0.95 | A, B   |
| 9PUB   | X-ray  |           0.95 | J, K   |
| 1LUQ   | X-ray  |           0.96 | A, B   |
| 2GH7   | X-ray  |           1.00 | A, B   |

Table 1.1: The streptavidin structures with the highest resolution
(X-ray) in the PDB, from the UniProt entry P22629.

This page uses **3RY2**, wild-type core streptavidin with biotin at 0.95
Å (Le Trong et al., *Acta Cryst. D* **67**, 813 (2011),
[doi:10.1107/S0907444911027806](https://doi.org/10.1107/S0907444911027806)).
At this resolution even many hydrogen atoms show in the electron
density, although the PDB file, like most, contains no hydrogen atoms.
[`rcsb_structure()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md)
downloads it from the RCSB PDB, and
[`alphafold_structure()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md)
the model that AlphaFold predicted from the sequence alone (section
[3](#sec-compare)).

``` r

sav <- get_structure(rcsb_structure("3RY2"), "3RY2.pdb.gz")
sav
```

    <ouroboros_structure> RCSB PDB 3RY2, PDB, 2351 atoms
      WILD-TYPE CORE STREPTAVIDIN-BIOTIN COMPLEX AT ATOMIC RESOLUTION

``` r

af <- get_structure(alphafold_structure("P22629"), "AF-P22629-F1.pdb.gz")
af
```

    <ouroboros_structure> AlphaFold DB AF-P22629-F1 (UniProt P22629), PDB, 1329 atoms, mean pLDDT 84.8
      AlphaFold model of Streptavidin (P22629, v6)

[`structure_atoms()`](https://akihav-utu.github.io/Ouroboros/reference/structure_atoms.md)
gives the atoms as a data frame, one row per atom, with the columns of
the PDB format ([Table 1.2](#tbl-composition)). The asymmetric unit of
3RY2 holds two protein chains, A and B, each with one biotin (BTN), plus
glycerol (GOL) and crystal water (HOH). The crystal contains the
biologically active tetramer; the other two chains are copies of A and B
made by the crystal symmetry.

``` r

atoms <- structure_atoms(sav)
kind <- ifelse(atoms$record == "ATOM", "protein",
               ifelse(atoms$resname == "HOH", "water", atoms$resname))
comp <- aggregate(list(atoms = atoms$serial),
                  list(chain = atoms$chain, part = kind), length)
comp$residues <- mapply(function(ch, k) {
  sel <- atoms$chain == ch & kind == k
  length(unique(paste(atoms$resno[sel], atoms$icode[sel])))
}, comp$chain, comp$part)
comp <- comp[order(comp$chain, match(comp$part, c("protein", "BTN", "GOL", "water"))), ]
knitr::kable(comp, row.names = FALSE,
             col.names = c("chain", "part", "atoms", "residues"))
```

| chain | part    | atoms | residues |
|:------|:--------|------:|---------:|
| A     | protein |   905 |      121 |
| A     | BTN     |    16 |        1 |
| A     | GOL     |     6 |        1 |
| A     | water   |   149 |      149 |
| B     | protein |   909 |      122 |
| B     | BTN     |    16 |        1 |
| B     | GOL     |    12 |        2 |
| B     | water   |   130 |      130 |

Table 1.2: Contents of the PDB entry 3RY2 (first alternate location of
each atom; the entry has no hydrogen atoms).

## 2 Motions from an elastic network

A protein is not rigid: loops and termini move more than the core. An
**elastic network model** replaces the protein by its Cα atoms, joined
by identical springs to all neighbours within 15 Å. The normal modes of
this network, as in the vibrations of a molecule, describe the slow,
collective motions; the anisotropic network model (ANM; Atilgan et al.,
*Biophys. J.* **80**, 505 (2001),
[doi:10.1016/S0006-3495(01)76033-X](https://doi.org/10.1016/S0006-3495(01)76033-X))
keeps their directions. No force field and no energy minimisation are
needed: the crystal structure is the minimum by construction, and the
calculation takes a fraction of a second.

``` r

anm <- anm_modes(sav)
anm
```

    <anm_modes> 243 residues (chains A,B), cutoff 15 A, 20 modes
      RCSB PDB 3RY2
      lowest eigenvalues: 0.652 1.02 1.16 1.59 1.84
      fluctuations vs crystallographic B-factors: r = 0.75

The mean-square fluctuation of each Cα, summed over the modes, can be
compared with the crystallographic **B-factors**, which measure how much
each atom is smeared out in the crystal. The network has one free
parameter, the spring constant;
[`anm_modes()`](https://akihav-utu.github.io/Ouroboros/reference/anm_modes.md)
fits it so that the predicted B-factors have the same mean as the
measured ones ([Figure 2.1](#fig-fluctuations)). The correlation is r =
0.75: both put the largest motions at the chain termini and in the
surface loops around residues 64-67, 98-101 and 115-118. The loop of
residues 45-52, which closes over biotin, is no more mobile than the
rest in the crystal, where biotin holds it in place.

``` r

plot_fluctuations(anm)
```

![](proteins_files/figure-html/fig-fluctuations-1.png)

Figure 2.1: Cα B-factors of 3RY2 (measured) and from the anisotropic
network model (scaled to the same mean), for both chains. Hover for the
residue.

The two chains are fitted together, so their contacts stiffen each
other. For a single chain of the older streptavidin structure 1STP the
correlation is much lower (about 0.2), because the residues at the
missing interfaces of the tetramer look too free.

[Figure 2.2](#fig-structure) shows the structure, its B-factors and the
two slowest modes as animations (exaggerated: the amplitude is 3 Å; 10
frames, interpolated, keep the page smaller).

``` r

structure_views <- list(
  "Chains A and B" = NGLVieweR_structure(sav),
  "B-factors" = NGLVieweR_structure(sav, color = "bfactor"),
  "ANM mode 1" = NGLVieweR_structure(sav, representation = NULL) |>
    addNormalMode(anm, mode = 1, nframes = 10, interpolateType = "linear"),
  "ANM mode 2" = NGLVieweR_structure(sav, representation = NULL) |>
    addNormalMode(anm, mode = 2, nframes = 10, interpolateType = "linear"))
NGLVieweR_gallery(structure_views, ncol = 4)
```

Figure 2.2: Streptavidin with biotin (3RY2): the two chains, the
B-factors (blue low, red high), and the two slowest normal modes of the
elastic network model, animated. Click a picture to load the view.

## 3 Experiment and prediction

The AlphaFold DB holds predicted structures for almost every UniProt
sequence (Jumper et al., *Nature* **596**, 583 (2021),
[doi:10.1038/s41586-021-03819-2](https://doi.org/10.1038/s41586-021-03819-2);
Varadi et al., *Nucleic Acids Res.* **52**, D368 (2024),
[doi:10.1093/nar/gkad1011](https://doi.org/10.1093/nar/gkad1011)). The
model covers the whole precursor protein of 183 residues, numbered from
its first residue. Streptavidin is made with a signal peptide (residues
1-24 of the precursor) and is trimmed at both ends to the stable core;
3RY2 is this core streptavidin, residues 13-139 of the mature protein,
numbered from the first residue after the signal peptide. The two
numberings therefore differ by 24, and the model has two tails that the
crystal lacks: residues 1-37 and 159-183 of the precursor. Each residue
carries the **pLDDT** confidence score, stored where a PDB file has the
B-factor.

[`align_structures()`](https://akihav-utu.github.io/Ouroboros/reference/align_structures.md)
aligns the two sequences, pairs the Cα atoms and superposes the model on
the crystal structure with the Kabsch algorithm (*Acta Cryst. A* **32**,
922 (1976),
[doi:10.1107/S0567739476001873](https://doi.org/10.1107/S0567739476001873)).
Pairs more than twice the RMSD apart are left out and the fit is
repeated, so that the core is superposed and floppy ends do not pull it
away.

``` r

al <- align_structures(af, sav)
al
```

    <ouroboros_alignment> AlphaFold DB AF-P22629-F1 chain A on RCSB PDB 3RY2 chain A
      121 aligned residues (100% identical); Calpha RMSD 1.06 A, core 0.23 A (93 residues)
      largest deviations: LYS134 9.7 A, VAL133 4.1 A, LYS132 1.6 A, ASN49 1.4 A, ALA100 1.3 A

``` r

# mean pLDDT of the model's residues before and after the aligned part
ca <- structure_atoms(af)
ca <- ca[ca$atom == "CA", ]
aligned <- range(al$residues$resno)
tail_plddt <- c("N-terminal" = mean(ca$b[ca$resno < aligned[1]]),
                "C-terminal" = mean(ca$b[ca$resno > aligned[2]]))
tail_plddt
```

    N-terminal C-terminal
      54.63162   76.26360 

The core agrees to 0.23 Å over 93 residues: about the precision of a
good crystal structure. [Figure 3.1](#fig-deviation) shows where the two
differ. The largest distances are at the C-terminal end of the crystal
structure (Lys134, Val133), although the model is very confident there
(pLDDT above 95). AlphaFold is not wrong here: in the crystal Lys134 is
the last residue of the trimmed core chain, free to point elsewhere,
while in the model the chain continues into the C-terminal tail and
holds these residues in its path. The other differences, 1-1.4 Å, are in
surface loops, among them the loop 45-52 over the biotin site, which in
the crystal is closed over the ligand (the model is predicted from the
sequence alone, without biotin).

``` r

d <- al$residues
d$label <- sprintf("%s%d<br>distance %.2f Å<br>pLDDT %.1f",
                   paste0(substr(d$resname_ref, 1, 1), tolower(substr(d$resname_ref, 2, 3))),
                   d$resno_ref, d$distance, d$b)
plot_ly(d, x = ~resno_ref, y = ~distance, type = "scatter", mode = "lines+markers",
        text = ~label, hoverinfo = "text",
        line = list(color = "grey", width = 1),
        marker = list(color = ~b, colorscale = list(c(0, "#FF7D45"), c(0.5, "#FFDB13"),
                                                    c(0.75, "#65CBF3"), c(1, "#0053D6")),
                      cmin = 50, cmax = 100, size = 7, symbol = ifelse(d$core, "circle", "circle-open"),
                      colorbar = list(title = "pLDDT"))) |>
  layout(xaxis = list(title = "residue number (3RY2)"),
         yaxis = list(title = "Cα distance (Å)", type = "log"))
```

Figure 3.1: Cα distance between the AlphaFold model and 3RY2 (chain A)
after superposition, coloured by the model’s pLDDT. Open circles:
residues left out of the core fit. Hover for the residue.

In 3D ([Figure 3.2](#fig-superposition)), the model is drawn as a second
structure over the crystal structure
([`addStructure()`](https://akihav-utu.github.io/Ouroboros/reference/addStructure.md)).
The first view shows only the part of the model that is aligned with the
crystal structure (residues 38-158 of the precursor), coloured by its
distance from it. The second shows the whole model coloured by pLDDT:
the long N-terminal tail is the signal peptide and the stretch trimmed
off in core streptavidin, predicted with low confidence (mean pLDDT 55;
the C-terminal tail 76) as an extended chain. It is not a structure that
AlphaFold claims, but its way of drawing residues it cannot place; such
tails should be left out or treated with care.

``` r

compare_views <- list(
  "Distance from 3RY2" = NGLVieweR_structure(sav, color = "lightgrey") |>
    addStructure(al, color = "deviation",
                 param = list(sele = paste(aligned, collapse = "-"))),
  "pLDDT" = NGLVieweR_structure(sav, color = "lightgrey", param = list(opacity = 0.4)) |>
    addStructure(al, color = "plddt"))
NGLVieweR_gallery(compare_views, ncol = 2)
```

Figure 3.2: The AlphaFold model of streptavidin superposed on 3RY2
(grey): the aligned part coloured by the Cα distance (white 0 Å to red 3
Å or more), and the whole model, with the tails that core streptavidin
lacks, coloured by pLDDT (orange low, dark blue very high). Click a
picture to load the view.

## 4 The binding site

[`binding_site()`](https://akihav-utu.github.io/Ouroboros/reference/binding_site.md)
cuts the ligand and its surroundings out of the protein: every residue
with a heavy atom within `cutoff` of the ligand, whole. Quantum
chemistry needs more than the crystal gives:

- **Hydrogen atoms.** X-ray structures rarely have them all; they are
  placed from the ideal geometries of the wwPDB **Chemical Component
  Dictionary**
  ([`rcsb_chem_comp()`](https://akihav-utu.github.io/Ouroboros/reference/rcsb_chem_comp.md)),
  and rotatable OH, SH, NH₃⁺ and CH₃ groups are turned to make hydrogen
  bonds and avoid clashes.
- **Protonation at pH 7.** Asp, Glu and carboxylic acids lose a proton,
  Lys and Arg gain one; histidine is protonated on the nitrogen that
  faces an acceptor.
- **Caps.** Where a peptide bond to the rest of the chain is cut, a link
  atom (here hydrogen) fills the valence, so the fragment is a
  closed-shell molecule.

``` r

site <- binding_site(sav, "BTN", cutoff = 4)
site
```

    <ouroboros_site> BTN A5001 in RCSB PDB 3RY2: 310 atoms, net charge -2, 16 residues
      ASN23:A LEU25:A SER27:A TYR43:A SER45:A VAL47:A GLY48:A ASN49:A TRP79:A
      ALA86:A SER88:A THR90:A TRP92:A TRP108:A LEU110:A ASP128:A(-1)
      C99H159N23O28S

The site has 310 atoms, 16 residues around biotin and a net charge of
-2: biotin’s carboxylate and Asp128 ([Table 4.1](#tbl-site)).

``` r

r <- attr(site, "residues")
knitr::kable(data.frame(residue = paste0(substr(r$resname, 1, 1), tolower(substr(r$resname, 2, 3)),
                                         r$resno),
                        chain = r$chain, distance = r$distance, charge = r$charge),
             col.names = c("residue", "chain", "distance (Å)", "charge"), digits = 2)
```

| residue | chain | distance (Å) | charge |
|:--------|:------|-------------:|-------:|
| Asn23   | A     |         3.01 |      0 |
| Leu25   | A     |         3.64 |      0 |
| Ser27   | A     |         2.70 |      0 |
| Tyr43   | A     |         2.70 |      0 |
| Ser45   | A     |         2.98 |      0 |
| Val47   | A     |         3.59 |      0 |
| Gly48   | A     |         3.65 |      0 |
| Asn49   | A     |         2.84 |      0 |
| Trp79   | A     |         3.51 |      0 |
| Ala86   | A     |         3.85 |      0 |
| Ser88   | A     |         2.81 |      0 |
| Thr90   | A     |         3.40 |      0 |
| Trp92   | A     |         3.78 |      0 |
| Trp108  | A     |         3.31 |      0 |
| Leu110  | A     |         3.80 |      0 |
| Asp128  | A     |         2.81 |     -1 |

Table 4.1: Residues of the biotin site in 3RY2 (heavy atom within 4 Å of
biotin): shortest heavy-atom distance to biotin and charge at pH 7.

Biotin’s ureido oxygen accepts hydrogen bonds from Asn23, Ser27 and
Tyr43; its ureido NH groups donate to Ser45 and Asp128; the carboxylate
accepts from the backbone NH of Asn49 and from Ser88; the sulfur sits
next to Thr90; and the tryptophans 79, 92 and 108 wrap the ring system
(in the tetramer also Trp120 of the neighbouring subunit, which the
asymmetric unit lacks; section [7](#sec-next)). [Figure 4.1](#fig-site)
shows the site in the protein with these contacts, and the cut-out
cluster with all hydrogens and caps.

``` r

site_views <- list(
  "In the protein" = NGLVieweR_structure(sav, color = "lightgrey", param = list(opacity = 0.5)) |>
    addBindingSite(site),
  "Cluster for quantum chemistry" = NGLVieweR_mole(site))
NGLVieweR_gallery(site_views, ncol = 2)
```

Figure 4.1: The biotin site of 3RY2: in the protein, with hydrogen bonds
(dashed) and residue labels, and as the cluster that quantum chemistry
would use (hydrogens added, cut bonds capped with H). Click a picture to
load the view.

The cluster can be written as an SDF file with bond orders and charges
(`write_sdf(site, "site.sdf")`) for other programs.

## 5 The protein as point charges

The rest of the protein acts on the site mainly through its electric
field.
[`protein_charges()`](https://akihav-utu.github.io/Ouroboros/reference/protein_charges.md)
gives each atom outside the site its partial charge from the Amber
ff14SB force field (Maier et al., *J. Chem. Theory Comput.* **11**, 3696
(2015),
[doi:10.1021/acs.jctc.5b00255](https://doi.org/10.1021/acs.jctc.5b00255)),
read from the force-field files of OpenMM (Eastman et al., *J. Phys.
Chem. B* **128**, 109 (2024),
[doi:10.1021/acs.jpcb.3c06662](https://doi.org/10.1021/acs.jpcb.3c06662)).
Far from the site the hydrogens are folded into their heavy atoms
(united atoms); within 6 Å of the site the hydrogens are placed and
carry their own charges, because the N-H and O-H dipoles that donate
hydrogen bonds to the site would otherwise be lost. Residues cut by the
site keep integer charges.

``` r

mm <- protein_charges(sav, exclude = site)
c(point_charges = nrow(mm), total_charge = round(sum(mm$charge), 3))
```

    point_charges  total_charge
             1814             2 

Glycerol and the second biotin (chain B) have no force-field charges and
are left out, as the message says. The second biotin’s carboxylate is 23
Å away.

## 6 Biotin in its pocket

### 6.1 Two calculations

Biotin is taken from the site as its own fragment
([`site_fragments()`](https://akihav-utu.github.io/Ouroboros/reference/site_fragments.md)):
31 atoms with the carboxylate deprotonated, charge −1. B3LYP/def2-SVP
with density fitting, once in vacuum and once with the protein’s point
charges added to the one-electron Hamiltonian
([`qmmm_mm_charge()`](https://rdrr.io/pkg/RPySCF/man/qmmm_add_mm_charges.html),
a simple **electrostatic embedding**). Each takes about half a minute.

``` r

biotin <- site_fragments(site)$ligand
mol <- gto_M(atom = as_atom(biotin), basis = "def2-svp",
             charge = attr(biotin, "charge"), verbose = 0L)
biotin_scf <- function(charges = NULL) {
  mf <- dft_RKS(mol)
  mf$xc <- "b3lyp"
  mf <- mf$density_fit()
  if (!is.null(charges)) {
    mf <- qmmm_mm_charge(mf, as.matrix(charges[c("x", "y", "z")]), charges$charge,
                         unit = "Angstrom")
  }
  invisible(mf$kernel())
  mf
}
mf_vac <- biotin_scf()
mf_pocket <- biotin_scf(mm)
c(basis_functions = mol$nao_nr(), vacuum = mf_vac$e_tot, pocket = mf_pocket$e_tot)
```

    basis_functions          vacuum          pocket
            303.000       -1122.877       -1122.920 

### 6.2 Orbital energies

The protein lowers all of biotin’s orbital energies by about 1 eV
([Figure 6.1](#fig-mo-levels)): the pocket around a bound anion is
positive. In first order, an orbital’s energy shifts by the potential
energy of an electron in the field of the charges, −φ, averaged over the
orbital. Weighting the potential at each atom, φ_A, by the orbital’s
Mulliken population on that atom, p_A, gives Δε ≈ −Σ p_A φ_A from the
vacuum orbitals alone.

``` r

plot_mo_levels(list(vacuum = mf_vac, pocket = mf_pocket), n = 3)
```

Figure 6.1: Orbital energies of biotin (B3LYP/def2-SVP) in vacuum and in
the field of the protein’s point charges. Hover for the energies.

``` r

bohr <- 0.529177210903                          # Å per Bohr
xyz <- as.matrix(biotin[c("x", "y", "z")])
q_xyz <- as.matrix(mm[c("x", "y", "z")])
phi <- apply(xyz, 1, function(p) sum(mm$charge / sqrt(colSums((t(q_xyz) - p)^2)))) * bohr
S <- mol$intor_symmetric("int1e_ovlp")
ao <- mol$aoslice_by_atom()[, 3:4]              # first and last + 1 AO of each atom
population <- function(mf, k) {                 # Mulliken population of orbital k per atom
  C <- mf$mo_coeff[, k]
  v <- C * (S %*% C)
  apply(ao, 1, function(a) sum(v[(a[1] + 1):a[2]]))
}
homo <- max(which(mf_vac$mo_occ > 0))
orbitals <- c("HOMO-2" = homo - 2, "HOMO-1" = homo - 1, HOMO = homo, LUMO = homo + 1)
shifts <- do.call(rbind, lapply(names(orbitals), function(o) {
  k <- orbitals[[o]]
  p <- population(mf_vac, k)
  top <- order(-p)[1:2]
  data.frame(orbital = o, vacuum = mf_vac$mo_energy[k] * hartree_ev,
             pocket = mf_pocket$mo_energy[k] * hartree_ev,
             shift = (mf_pocket$mo_energy[k] - mf_vac$mo_energy[k]) * hartree_ev,
             predicted = -sum(p * phi) * hartree_ev,
             atoms = paste(sprintf("%s %.0f %%", biotin$atom[top], 100 * p[top]), collapse = ", "))
}))
```

``` r

knitr::kable(shifts, digits = 2, row.names = FALSE,
             col.names = c("orbital", "vacuum", "pocket", "shift", "predicted", "largest populations"))
```

| orbital | vacuum | pocket | shift | predicted | largest populations |
|:--------|-------:|-------:|------:|----------:|:--------------------|
| HOMO-2  |  -0.81 |  -1.92 | -1.11 |     -1.04 | O11 44 %, O12 32 %  |
| HOMO-1  |  -0.69 |  -1.77 | -1.08 |     -0.97 | O12 49 %, O11 48 %  |
| HOMO    |  -0.09 |  -1.17 | -1.08 |     -0.95 | O12 54 %, O11 39 %  |
| LUMO    |   2.76 |   1.21 | -1.55 |     -1.55 | S1 31 %, H62 19 %   |

Table 6.1: Frontier orbitals of biotin (B3LYP/def2-SVP): energies in
vacuum and in the pocket (eV), the shift, the first-order prediction −Σ
p_A φ_A from the protein’s potential at the atoms, and the two atoms
with the largest Mulliken populations (vacuum).

The three highest occupied orbitals are the lone pairs of the
carboxylate oxygens O11 and O12; the LUMO lies on the sulfur and the C-H
bonds next to it. The first-order estimate reproduces the shifts to
within 0.1 eV; the rest is the polarisation of biotin’s electrons by the
field. The potential of the protein is positive on every atom of biotin,
from 0.77 V to 1.97 V. In vacuum the HOMO of the anion is only 0.09 eV
below zero (its extra electron is barely bound); in the pocket it is
bound by 1.17 eV.

### 6.3 Electrostatic potential

[Figure 6.2](#fig-potential) shows this in 3D. Biotin’s own
electrostatic potential on its density surface
([`addMep()`](https://akihav-utu.github.io/Ouroboros/reference/addMep.md))
is negative almost everywhere, most strongly at the carboxylate. The
potential of the protein on the same surface
(`addMep(point_charges = )`) is positive everywhere, most strongly
around the ureido oxygen, where three hydrogen-bond donors point at it.
The atoms of biotin coloured by the protein’s potential show the same,
with values. The last two views show the HOMO and LUMO in the pocket.

``` r

in_pocket <- function() {
  NGLVieweR_structure(sav, color = "lightgrey", param = list(opacity = 0.3)) |>
    addBindingSite(site, contacts = FALSE, labels = FALSE)
}
potential_views <- list(
  "Potential of biotin" = in_pocket() |> addMep(mf_vac, nx = 40, ny = 40, nz = 40),
  "Potential of the protein" = in_pocket() |>
    addMep(mf_pocket, point_charges = mm, nx = 40, ny = 40, nz = 40),
  "Protein potential at the atoms (V)" = NGLVieweR_mole(biotin) |>
    addAtomValues(phi * hartree_ev, palette = c("white", "#6baed6"),
                  domain = c(0, 2), digits = 2),
  "HOMO" = in_pocket() |> addOrbital(mf_pocket, "HOMO", nx = 40, ny = 40, nz = 40),
  "LUMO" = in_pocket() |> addOrbital(mf_pocket, "LUMO", nx = 40, ny = 40, nz = 40))
NGLVieweR_gallery(potential_views, ncol = 5)
```

Figure 6.2: Biotin in the streptavidin pocket (B3LYP/def2-SVP, protein
as point charges). The electrostatic potential of biotin on its 0.002
e/Bohr³ density surface (red negative, blue positive); the potential of
the protein on the same surface; biotin’s atoms coloured by the
protein’s potential (V); the HOMO and the LUMO in the pocket. The site
residues are drawn as sticks. Click a picture to load the view.

## 7 Further steps

The same building blocks lead to the next questions; these calculations
take longer and are not run on this page.

- **Interaction energies per residue.** `interaction_energies(site)`
  computes the interaction of the ligand with each residue of the site
  (DFT with D4 dispersion and the counterpoise correction), and
  [`plot_interactions()`](https://akihav-utu.github.io/Ouroboros/reference/plot_interactions.md)
  and `addBindingSite(values = )` show them. Each residue takes a few
  minutes with def2-SVP. With `cap = "CH3"` in
  [`binding_site()`](https://akihav-utu.github.io/Ouroboros/reference/binding_site.md)
  the cut bonds are capped with methyl groups instead of hydrogen,
  closer to the real backbone.
- **Chromophores and excited states.** For a chromophore bonded into the
  chain, such as that of the green fluorescent protein,
  `binding_site(gfp, "CRO", cutoff = 0, cap = "CH3")` cuts out the
  chromophore alone; TDDFT in the field of
  [`protein_charges()`](https://akihav-utu.github.io/Ouroboros/reference/protein_charges.md)
  gives the shift of its absorption by the protein, and
  [`addExcitationDensity()`](https://akihav-utu.github.io/Ouroboros/reference/excitation_density.md)
  shows where the electron goes.
- **The biological assembly.** The asymmetric unit of 3RY2 has two of
  the four chains, so Trp120 of the neighbouring subunit is missing from
  the chain-A site and from the point charges.

**Summary.** UniProt, the PDB and the AlphaFold DB give the sequence,
the experimental structures and a predicted model. An elastic network
model, computed in a fraction of a second, reproduces the pattern of the
B-factors (r = 0.75). The AlphaFold model matches the crystal core to
0.23 Å; it differs at the trimmed C-terminal end of the core chain and
by about 1 Å in surface loops, and it adds the tails that core
streptavidin lacks, the N-terminal one predicted with low confidence.
[`binding_site()`](https://akihav-utu.github.io/Ouroboros/reference/binding_site.md)
turns the pocket into a molecule for quantum chemistry, and
[`protein_charges()`](https://akihav-utu.github.io/Ouroboros/reference/protein_charges.md)
the rest of the protein into point charges. DFT on biotin in this field
shows a pocket whose potential is positive everywhere on the ligand: it
lowers biotin’s orbitals by about 1 eV, almost exactly as the
first-order estimate from the potential predicts.

## Session information

``` r

cat(sprintf("PySCF %s, R %s, Ouroboros %s, RPySCF %s\n",
            pyscf_version(), getRversion(),
            packageVersion("Ouroboros"), packageVersion("RPySCF")))
```

    PySCF 2.15.0, R 4.5.3, Ouroboros 0.1.0, RPySCF 0.0.1
