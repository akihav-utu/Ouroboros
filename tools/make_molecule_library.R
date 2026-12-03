# Builds the Ouroboros molecule libraries: the starter library
# inst/extdata/molecules.sdf (set "molecules") and the nucleobases and amino
# acids, inst/extdata/biomolecules.sdf (set "biomolecules").
#
#   Rscript tools/make_molecule_library.R [set] [cache] [budget]
#
# Run from the package root. Three stages, cached in the folder `cache`
# (default tools/cache/molecule_library or tools/cache/biomolecule_library), so the
# script can be rerun until all molecules are done; one run starts no new
# optimisation after `budget` seconds (default 240, the 5-minute rule):
#
#   1. start geometries: the PubChem 3D conformer of the CID below; when
#      PubChem has none, or stores another tautomer or no stereochemistry
#      (start = "smiles"), RDKit from the SMILES (smiles_molecule()); metal
#      complexes, SF6 and the diatomics with Li or I are built by hand.
#   2. a short optimisation, B3LYP/6-31G* (HI: def2-SVP with its ECP) with density fitting
#      (geomopt_trajectory(), geomeTRIC), from the symmetrised start.
#   3. symmetrisation of the optimised geometry (symmetrize_geometry()
#      below), the point group (PySCF's detect_symm, PySCF's names, e.g.
#      "Dooh"), and the library file with its data fields.
#
# Needs Ouroboros, RPySCF, PySCF, geomeTRIC and RDKit.

suppressPackageStartupMessages(library(Ouroboros))
args <- commandArgs(trailingOnly = TRUE)
set <- if (length(args) >= 1) args[1] else "molecules"
stopifnot(set %in% c("molecules", "biomolecules"))
cache <- if (length(args) >= 2) args[2] else
  file.path("tools", "cache", if (set == "molecules") "molecule_library" else "biomolecule_library")
budget <- if (length(args) >= 3) as.numeric(args[3]) else 240
out_file <- file.path("inst", "extdata", paste0(set, ".sdf"))
dir.create(cache, showWarnings = FALSE, recursive = TRUE)
method <- list(xc = "b3lyp", basis = "6-31g*")

# ---- the molecules ---------------------------------------------------------
# name: key (lower case, no spaces); title: shown name; cid: PubChem CID
# (NA: built here); smiles: used when PubChem has no 3D record (and stored
# for the built ones); spin: PySCF's 2S; point_group: expected (PySCF names)
# start: NA (PubChem 3D, else SMILES), "smiles" (always RDKit from the
# SMILES) or "build" (built here); basis/ecp: the optimisation basis
mol_spec <- function(name, title, category, cid, formula, point_group,
                     caption, description, smiles = NA, charge = 0L, spin = 0L,
                     start = NA, basis = "6-31g*", ecp = NA) {
  data.frame(name = name, title = title, category = category, cid = cid,
             formula = formula, point_group = point_group, caption = caption,
             description = description, smiles = smiles, charge = charge,
             spin = spin, start = start, basis = basis, ecp = ecp,
             stringsAsFactors = FALSE)
}
categories <- c("diatomics", "small polyatomics", "hydrocarbons and pi systems",
                "functional groups", "biomolecules and drugs", "special cases")
spec <- rbind(
  # diatomics
  mol_spec("hydrogen", "Hydrogen", categories[1], 783L, "H2", "Dooh",
           "The simplest molecule: one &sigma; bond from two 1s orbitals.",
           paste("Two electrons in the bonding &sigma;<sub>g</sub> orbital, the antibonding",
                 "&sigma;<sub>u</sub> empty. The standard test case for basis sets (STO vs. GTO),",
                 "bond dissociation, and the failure of restricted Hartree-Fock at long distance."),
           smiles = "[H][H]"),
  mol_spec("nitrogen", "Nitrogen", categories[1], 947L, "N2", "Dooh",
           "Triple bond: one &sigma; and two &pi; bonds.",
           paste("Because of s-p mixing the highest occupied level is 3&sigma;<sub>g</sub>, above the",
                 "degenerate 1&pi;<sub>u</sub> pair (photoelectron spectra; DFT agrees). Hartree-Fock",
                 "orbital energies give the opposite order, a known failure of Koopmans' theorem.",
                 "In O<sub>2</sub> the &sigma; level lies below the &pi; levels."),
           smiles = "N#N"),
  mol_spec("oxygen", "Oxygen (triplet)", categories[1], 977L, "O2", "Dooh",
           "Ground state is a triplet: two unpaired electrons in &pi;*.",
           paste("The two degenerate &pi;* orbitals hold one electron each with parallel spins",
                 "(Hund's rule), which makes O<sub>2</sub> paramagnetic. Use an open-shell method",
                 "(UHF/UKS or ROHF, spin = 2) and look at the spin density."),
           smiles = "O=O", spin = 2L),
  mol_spec("carbon_monoxide", "Carbon monoxide", categories[1], 281L, "CO", "Coov",
           "Heteronuclear triple bond; HOMO is a carbon lone pair.",
           paste("Isoelectronic with N<sub>2</sub>, but the orbitals are polarised: the HOMO",
                 "(5&sigma;) is mostly on carbon, which is why CO binds to metals through C.",
                 "The small dipole moment has its negative end on carbon, against",
                 "electronegativity; Hartree-Fock gets even its sign wrong."),
           smiles = "[C-]#[O+]"),
  mol_spec("hydrogen_fluoride", "Hydrogen fluoride", categories[1], 14917L, "FH", "Coov",
           "Strongly polar bond; three lone pairs on F.",
           paste("Electron density is pulled towards fluorine: large partial charges and dipole.",
                 "The HOMO is a degenerate pair of fluorine 2p lone pairs (&pi; symmetry).",
                 "Good for atomic charges and the electrostatic potential."),
           smiles = "F"),
  # small polyatomics
  mol_spec("water", "Water", categories[2], 962L, "H2O", "C2v",
           "Bent molecule with two lone pairs; the standard reference.",
           paste("The two lone pairs are not equivalent in the canonical orbitals: the HOMO",
                 "(1b<sub>1</sub>) is a pure p orbital perpendicular to the plane, HOMO-1 (3a<sub>1</sub>)",
                 "lies in the plane. Small enough for every method and basis set."),
           smiles = "O"),
  mol_spec("ammonia", "Ammonia", categories[2], 222L, "H3N", "C3v",
           "Pyramidal, with one lone pair (the HOMO).",
           paste("The lone pair points along the threefold axis; the N-H bonding orbitals",
                 "include a degenerate e pair. The umbrella inversion through the planar (D<sub>3h</sub>)",
                 "structure is a classic potential-energy scan."),
           smiles = "N"),
  mol_spec("methane", "Methane", categories[2], 297L, "CH4", "Td",
           "Tetrahedral; triply degenerate t<sub>2</sub> orbitals.",
           paste("The canonical orbitals are one a<sub>1</sub> and three degenerate t<sub>2</sub> orbitals,",
                 "not four equivalent sp<sup>3</sup> bonds; localised orbitals give the sp<sup>3</sup>",
                 "picture. Photoelectron spectra show the two levels."),
           smiles = "C"),
  mol_spec("carbon_dioxide", "Carbon dioxide", categories[2], 280L, "CO2", "Dooh",
           "Linear; no dipole, but a quadrupole and IR-active bends.",
           paste("Symmetric linear molecule with degenerate &pi; orbitals. Its four vibrations",
                 "(symmetric and antisymmetric stretch, doubly degenerate bend) are a textbook",
                 "example of IR and Raman selection rules."),
           smiles = "O=C=O"),
  mol_spec("ozone", "Ozone", categories[2], 24823L, "O3", "C2v",
           "Bent, with resonance and some diradical character.",
           paste("Two equivalent O-O bonds (resonance between two Lewis structures). Ozone has",
                 "a low-lying LUMO and partial diradical character, so single-reference methods",
                 "such as Hartree-Fock describe it poorly; compare HF, DFT and correlated methods."),
           smiles = "[O-][O+]=O"),
  mol_spec("boron_trifluoride", "Boron trifluoride", categories[2], 6356L, "BF3", "D3h",
           "Trigonal planar; empty p orbital on boron (LUMO).",
           paste("Boron has only six valence electrons; the empty 2p<sub>z</sub> orbital perpendicular",
                 "to the plane is the LUMO, which makes BF<sub>3</sub> a Lewis acid. Show the LUMO",
                 "and the electrostatic potential."),
           smiles = "B(F)(F)F"),
  mol_spec("formaldehyde", "Formaldehyde", categories[2], 712L, "CH2O", "C2v",
           "The simplest carbonyl: oxygen lone pair (n) and &pi;* orbitals.",
           paste("The HOMO is an in-plane oxygen lone pair (n), the LUMO the C=O &pi;* orbital.",
                 "The lowest excited state is the n&rarr;&pi;* transition; the getting-started",
                 "vignette follows this molecule."),
           smiles = "C=O"),
  # hydrocarbons and pi systems
  mol_spec("ethane", "Ethane", categories[3], 6324L, "C2H6", "D3d",
           "Staggered conformation; the C-C single bond.",
           paste("The staggered conformation is the minimum, the eclipsed one (D<sub>3h</sub>) the",
                 "transition state of methyl rotation; a scan of the H-C-C-H dihedral shows the",
                 "threefold barrier."),
           smiles = "CC"),
  mol_spec("ethylene", "Ethylene", categories[3], 6325L, "C2H4", "D2h",
           "Planar; an isolated C=C &pi; bond (HOMO) and &pi;* (LUMO).",
           paste("The simplest &pi; system: the HOMO and LUMO are the &pi; and &pi;* orbitals",
                 "perpendicular to the molecular plane. The &pi;&rarr;&pi;* excitation and the twist",
                 "about the double bond are standard examples."),
           smiles = "C=C"),
  mol_spec("acetylene", "Acetylene", categories[3], 6326L, "C2H2", "Dooh",
           "Linear; two perpendicular &pi; bonds (a degenerate pair).",
           paste("The C&equiv;C triple bond has one &sigma; and two degenerate &pi; bonds; together",
                 "they form a cylindrically symmetric electron density. The C-H bonds are",
                 "sp hybrids and fairly acidic."),
           smiles = "C#C"),
  mol_spec("butadiene", "1,3-Butadiene (s-trans)", categories[3], 7845L, "C4H6", "C2h",
           "Conjugated diene: four &pi; orbitals as in H&uuml;ckel theory.",
           paste("The four &pi; molecular orbitals have 0, 1, 2 and 3 nodes, as in the H&uuml;ckel",
                 "model; HOMO and LUMO decide the Diels-Alder reactivity. The s-trans conformer",
                 "is the most stable; s-cis/gauche is reached by rotation about the central bond."),
           smiles = "C=CC=C"),
  mol_spec("benzene", "Benzene", categories[3], 241L, "C6H6", "D6h",
           "Aromatic ring; degenerate e<sub>1g</sub> HOMO and e<sub>2u</sub> LUMO pairs.",
           paste("Six &pi; electrons delocalised over the ring. The &pi; orbitals form the a<sub>2u</sub>,",
                 "e<sub>1g</sub> (HOMO), e<sub>2u</sub> (LUMO) and b<sub>2g</sub> levels. Degenerate",
                 "orbitals can be mixed freely, so their pictures depend on the program; use",
                 "symmetry for labelled orbitals."),
           smiles = "C1=CC=CC=C1"),
  mol_spec("naphthalene", "Naphthalene", categories[3], 931L, "C10H8", "D2h",
           "Two fused aromatic rings; a larger &pi; system.",
           paste("Ten &pi; electrons. The bonds are not all equal (the C1-C2 bonds are shorter",
                 "than C2-C3), and the HOMO-LUMO gap is smaller than in benzene; a step towards",
                 "polycyclic aromatics and graphene."),
           smiles = "C1=CC=C2C=CC=CC2=C1"),
  mol_spec("cyclohexane", "Cyclohexane (chair)", categories[3], 8078L, "C6H12", "D3d",
           "Chair conformation with axial and equatorial hydrogens.",
           paste("The chair is strain-free, with six axial hydrogens parallel to the threefold",
                 "axis and six equatorial ones around the ring. The boat and twist-boat forms",
                 "are higher in energy; ring flipping swaps axial and equatorial positions."),
           smiles = "C1CCCCC1"),
  # functional groups
  mol_spec("methanol", "Methanol", categories[4], 887L, "CH4O", "Cs",
           "The simplest alcohol: an O-H group on a methyl.",
           paste("Hydrogen-bond donor and acceptor. The oxygen lone pairs and the polar O-H bond",
                 "are seen in the electrostatic potential; methyl rotation has a small threefold",
                 "barrier."),
           smiles = "CO"),
  mol_spec("ethanol", "Ethanol", categories[4], 702L, "C2H6O", "Cs",
           "An everyday molecule with trans and gauche conformers.",
           paste("Rotation about the C-O bond gives the trans (C<sub>s</sub>, shown) and two gauche",
                 "conformers, which are very close in energy: experiment finds trans slightly",
                 "lower, while B3LYP/6-31G* puts gauche about 1.5 kJ/mol lower. A good example",
                 "for conformer searches and dihedral scans."),
           smiles = "CCO"),
  mol_spec("acetic_acid", "Acetic acid", categories[4], 176L, "C2H4O2", "Cs",
           "Carboxylic acid: C=O and O-H on the same carbon.",
           paste("The syn form (O-H pointing towards C=O) is the most stable monomer; in the gas",
                 "phase acetic acid forms a doubly hydrogen-bonded dimer. Acidity comes from the",
                 "resonance-stabilised acetate anion."),
           smiles = "CC(=O)O"),
  mol_spec("acetone", "Acetone", categories[4], 180L, "C3H6O", "C2v",
           "The simplest ketone; a strongly polar carbonyl.",
           paste("A common solvent. The negative potential at oxygen and the electrophilic",
                 "carbonyl carbon explain its reactivity; the n&rarr;&pi;* excitation lies in the",
                 "near UV."),
           smiles = "CC(=O)C"),
  mol_spec("pyridine", "Pyridine", categories[4], 1049L, "C5H5N", "C2v",
           "Aromatic ring with nitrogen; in-plane N lone pair.",
           paste("Isoelectronic with benzene, but the nitrogen lone pair lies in the ring plane",
                 "and is not part of the aromatic &pi; system, so pyridine is a base. Compare its",
                 "orbitals with those of benzene."),
           smiles = "C1=CC=NC=C1"),
  mol_spec("phenol", "Phenol", categories[4], 996L, "C6H6O", "Cs",
           "Benzene with an OH group: a substituent on an aromatic ring.",
           paste("The oxygen lone pair donates into the ring, raising the HOMO and activating",
                 "the ortho and para positions; this can be seen in the HOMO and the",
                 "electrostatic potential. More acidic than alcohols."),
           smiles = "C1=CC=C(C=C1)O"),
  # biomolecules and drugs
  mol_spec("glycine", "Glycine", categories[5], 750L, "C2H5NO2", "Cs",
           "The simplest amino acid (neutral form, as in the gas phase).",
           paste("In the gas phase glycine is neutral (H<sub>2</sub>N-CH<sub>2</sub>-COOH); the",
                 "zwitterion is stable only in solution or crystals. It has several conformers",
                 "connected by internal hydrogen bonds."),
           smiles = "C(C(=O)O)N"),
  mol_spec("alanine", "L-Alanine", categories[5], 5950L, "C3H7NO2", "C1",
           "A chiral amino acid (S configuration).",
           paste("The methyl group makes C<sub>&alpha;</sub> a stereocentre; natural L-alanine is",
                 "(S). Mirror images have the same energy and orbitals, but different",
                 "optical rotation and circular dichroism."),
           smiles = "C[C@@H](C(=O)O)N"),
  mol_spec("adenine", "Adenine", categories[5], 190L, "C5H5N5", "Cs",
           "A DNA and RNA base (9H tautomer).",
           paste("A purine base that pairs with thymine or uracil through two hydrogen bonds.",
                 "Its electrostatic potential shows the donor and acceptor sites used in",
                 "base pairing; the amino group is nearly planar."),
           smiles = "C1=NC2=NC=NC(=C2N1)N"),
  mol_spec("caffeine", "Caffeine", categories[5], 2519L, "C8H10N4O2", "Cs",
           "A familiar drug-sized molecule (24 atoms).",
           paste("A methylated purine (xanthine). Large enough to show the cost of bigger basis",
                 "sets and methods; also the example molecule of the PubChem functions."),
           smiles = "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"),
  mol_spec("aspirin", "Aspirin", categories[5], 2244L, "C9H8O4", "C1",
           "Acetylsalicylic acid: several functional groups together.",
           paste("A benzene ring carrying a carboxylic acid and an ester; the conformation of",
                 "the two groups matters. A good example for atomic charges and the",
                 "electrostatic potential of a drug molecule."),
           smiles = "CC(=O)OC1=CC=CC=C1C(=O)O"),
  # special cases
  mol_spec("sulfur_hexafluoride", "Sulfur hexafluoride", categories[6], 17358L, "F6S", "Oh",
           "Octahedral; a hypervalent molecule.",
           paste("Six equivalent S-F bonds. Its bonding is described without d orbitals (strongly",
                 "ionic, multicentre bonds), but d polarisation functions on sulfur are needed for",
                 "good geometries and energies, a clear basis-set example."),
           smiles = "FS(F)(F)(F)(F)F"),
  mol_spec("ferrocene", "Ferrocene (eclipsed)", categories[6], 7611L, "C10H10Fe", "D5h",
           "Sandwich complex: iron between two cyclopentadienyl rings.",
           paste("An 18-electron complex; the iron d orbitals mix with the &pi; orbitals of the",
                 "rings. The eclipsed form (D<sub>5h</sub>) is the gas-phase minimum, the staggered",
                 "form (D<sub>5d</sub>) is close in energy. The heaviest molecule of the set."),
           smiles = "[CH-]1C=CC=C1.[CH-]1C=CC=C1.[Fe+2]")
)
spec_32 <- spec

# ---- the starter library: 40 molecules ------------------------------------
# Glycine, L-alanine and adenine moved to the biomolecule set; caffeine and
# aspirin, with isoindigo, form "drugs and dyes".
categories <- c("diatomics", "small polyatomics", "hydrocarbons and pi systems",
                "functional groups", "drugs and dyes", "special cases")
spec_more <- rbind(
  mol_spec("lithium_hydride", "Lithium hydride", categories[1], 62714L, "HLi", "Coov",
           "Ionic diatomic Li<sup>+</sup>H<sup>&minus;</sup> with only four electrons.",
           paste("The negative end is on hydrogen (a hydride); the dipole moment is large,",
                 "about 5.9 D. With four electrons, full configuration interaction is",
                 "affordable, which makes LiH a test case for correlated methods."),
           smiles = "[LiH]", start = "build"),
  mol_spec("lithium_fluoride", "Lithium fluoride", categories[1], 224478L, "FLi", "Coov",
           "A strongly ionic bond, Li<sup>+</sup>F<sup>&minus;</sup>.",
           paste("The dipole moment is about 6.3 D. Pulled apart, the molecule ends as neutral",
                 "atoms, not ions: the ionic and covalent potential curves cross, which is an",
                 "example of an avoided crossing."),
           smiles = "[Li]F", start = "build"),
  mol_spec("hydrogen_iodide", "Hydrogen iodide", categories[1], 24841L, "HI", "Coov",
           "A heavy atom: iodine's core is replaced by an effective core potential.",
           paste("Iodine has 53 electrons. The def2 basis sets replace its 28 inner electrons",
                 "by an effective core potential (ECP), which also includes the main",
                 "relativistic effects; this geometry is def2-SVP with that ECP. The bond is only",
                 "weakly polar."),
           smiles = "I", start = "build", basis = "def2-svp", ecp = "def2-svp"),
  mol_spec("hydrogen_cyanide", "Hydrogen cyanide", categories[2], 768L, "CHN", "Coov",
           "Linear, with a C&equiv;N triple bond.",
           paste("A weak acid with a large dipole moment (about 3.0 D), and a key molecule of",
                 "interstellar and prebiotic chemistry. Its isomerisation to HNC through a bent",
                 "transition state is a classic reaction-path example."),
           smiles = "C#N"),
  mol_spec("hydrogen_peroxide", "Hydrogen peroxide", categories[2], 784L, "H2O2", "C2",
           "Non-planar: the H-O-O-H dihedral is twisted (C<sub>2</sub>).",
           paste("The dihedral angle of about 112&deg; (gas phase) comes from the balance of",
                 "lone-pair repulsion and hyperconjugation; the planar trans and cis forms are",
                 "barriers to the torsion. The weak O-O bond makes peroxides oxidants."),
           smiles = "OO"),
  mol_spec("cyclopropane", "Cyclopropane", categories[3], 6351L, "C3H6", "D3h",
           "Strained three-membered ring with bent bonds.",
           paste("C-C-C angles of 60&deg; force the bonding orbitals to point outside the C-C",
                 "lines (bent or banana bonds); the ring strain is about 115 kJ/mol. The Walsh",
                 "orbitals give the ring some &pi;-like character."),
           smiles = "C1CC1"),
  mol_spec("toluene", "Toluene", categories[3], 1140L, "C7H8", "Cs",
           "Benzene with a methyl group, an almost free rotor.",
           paste("The sixfold barrier to methyl rotation is only a few cm<sup>-1</sup>, so the",
                 "methyl orientation hardly matters. The methyl group donates electron density",
                 "to the ring (hyperconjugation) and directs substitution to ortho and para."),
           smiles = "CC1=CC=CC=C1"),
  mol_spec("furan", "Furan", categories[3], 8029L, "C4H4O", "C2v",
           "Five-membered aromatic ring with oxygen.",
           paste("One oxygen lone pair is part of the six-&pi;-electron aromatic system, the",
                 "other lies in the ring plane. Furan is less aromatic than benzene and",
                 "reacts as a diene."),
           smiles = "C1=COC=C1"),
  mol_spec("urea", "Urea", categories[4], 1176L, "CH4N2O", "C2",
           "A carbonyl with two amino groups; strong hydrogen bonding.",
           paste("In the gas phase the amino groups are pyramidal and the molecule is not",
                 "planar, while in the crystal it is planar: a small energy difference decides",
                 "the structure. The first organic compound made from inorganic material",
                 "(W&ouml;hler, 1828)."),
           smiles = "C(=O)(N)N"),
  mol_spec("isoindigo", "Isoindigo", categories[5], 164610L, "C16H10N2O2", "C2",
           "A dye: two oxindole units joined by a C=C double bond.",
           paste("Conjugated and almost planar: the two halves are twisted by about 10&deg;",
                 "about the central C=C bond (C<sub>2</sub>). An electron acceptor used in",
                 "organic electronics.",
                 "PubChem stores an enol tautomer; this is the usual dione, built from the",
                 "SMILES."),
           smiles = "O=C1Nc2ccccc2/C1=C1\\C(=O)Nc2ccccc21", start = "smiles"),
  mol_spec("chromium_hexacarbonyl", "Chromium hexacarbonyl", categories[6], 25589L, "C6CrO6", "Oh",
           "Octahedral 18-electron complex: t<sub>2g</sub> occupied, e<sub>g</sub> empty.",
           paste("Six CO ligands donate &sigma; electrons to chromium and accept &pi;",
                 "back-donation from its occupied t<sub>2g</sub> d orbitals, which weakens the",
                 "C-O bonds (lower stretching frequency than in free CO)."),
           smiles = "[C-]#[O+].[C-]#[O+].[C-]#[O+].[C-]#[O+].[C-]#[O+].[C-]#[O+].[Cr]",
           start = "build")
)
spec_molecules <- function() {
  sp <- spec_32[!spec_32$name %in% c("glycine", "alanine", "adenine"), ]
  sp$category[sp$name %in% c("caffeine", "aspirin")] <- "drugs and dyes"
  sp$category[sp$name == "aspirin"] <- "drugs and dyes"
  sp <- rbind(sp, spec_more)
  sp$category <- factor(sp$category, levels = categories)
  sp <- sp[order(as.integer(sp$category), seq_len(nrow(sp))), ]
  rownames(sp) <- NULL
  sp
}

# ---- the biomolecule set: nucleobases and amino acids (28) -----------------
# Neutral forms, as in the gas phase (no zwitterions, side chains not
# ionised); L amino acids. The purines are the 9H tautomers, as in DNA and
# RNA (PubChem stores 7H), built from SMILES.
bio_categories <- c("nucleobases", "amino acids: nonpolar", "amino acids: aromatic",
                    "amino acids: polar", "amino acids: acidic", "amino acids: basic",
                    "amino acids: rare")
aa <- function(name, title, cat, cid, formula, caption, description, smiles = NA,
               start = NA, point_group = NA) {
  mol_spec(name, title, bio_categories[cat], cid, formula, point_group, caption,
           description, smiles = smiles, start = start)
}
spec_biomolecules <- function() {
  sp <- rbind(
    aa("adenine", "Adenine", 1, 190L, "C5H5N5", "A: purine base of DNA and RNA (9H tautomer).",
       paste("Pairs with thymine (DNA) or uracil (RNA) through two hydrogen bonds. The 9H",
             "tautomer is the one bound to the sugar in nucleotides. Also part of ATP, NAD",
             "and coenzyme A."), smiles = "Nc1ncnc2[nH]cnc12", start = "smiles"),
    aa("guanine", "Guanine", 1, 135398634L, "C5H5N5O", "G: purine base, pairs with cytosine.",
       paste("The keto-amino 9H tautomer, as in DNA and RNA. The G&middot;C pair has three",
             "hydrogen bonds and is more stable than A&middot;T. Guanine has the lowest",
             "ionisation energy of the bases, so it is oxidised first."),
       smiles = "Nc1nc2[nH]cnc2c(=O)[nH]1", start = "smiles"),
    aa("cytosine", "Cytosine", 1, 597L, "C4H5N3O", "C: pyrimidine base, pairs with guanine.",
       paste("The amino-keto form found in DNA and RNA. Methylation at C5 (5-methylcytosine)",
             "is the main epigenetic mark in DNA; deamination turns cytosine into uracil.")),
    aa("thymine", "Thymine", 1, 1135L, "C5H6N2O2", "T: pyrimidine base of DNA, pairs with adenine.",
       paste("5-Methyluracil. DNA uses thymine instead of uracil, so that uracil formed by",
             "cytosine deamination can be recognised as damage. UV light joins neighbouring",
             "thymines into dimers.")),
    aa("uracil", "Uracil", 1, 1174L, "C4H4N2O2", "U: pyrimidine base of RNA, pairs with adenine.",
       paste("Replaces thymine in RNA. In the diketo form shown here; the enol tautomers",
             "are much higher in energy.")),
    aa("hypoxanthine", "Hypoxanthine", 1, 135398638L, "C5H4N4O",
       "The base of inosine (9H tautomer).",
       paste("Formed by deamination of adenine. As inosine at the wobble position of tRNA",
             "anticodons it pairs with C, U or A, so one tRNA reads several codons."),
       smiles = "O=c1[nH]cnc2[nH]cnc12", start = "smiles"),
    aa("glycine", "Glycine", 2, 750L, "C2H5NO2", "Gly, G: no side chain; the only achiral amino acid.",
       paste("Neutral form as in the gas phase (the zwitterion exists only in solution and",
             "crystals). Flexible in proteins, frequent in turns and in collagen."),
       point_group = "Cs"),
    aa("alanine", "L-Alanine", 2, 5950L, "C3H7NO2", "Ala, A: methyl side chain.",
       paste("The simplest chiral amino acid; natural L-alanine is (S). Common in",
             "&alpha;-helices.")),
    aa("valine", "L-Valine", 2, 6287L, "C5H11NO2", "Val, V: branched isopropyl side chain.",
       paste("Branched at C<sub>&beta;</sub>, which favours &beta;-sheets. Hydrophobic,",
             "usually buried inside proteins.")),
    aa("leucine", "L-Leucine", 2, 6106L, "C6H13NO2", "Leu, L: isobutyl side chain.",
       paste("The most common amino acid in proteins; hydrophobic and helix-forming.",
             "Leucine zippers hold some DNA-binding proteins together.")),
    aa("isoleucine", "L-Isoleucine", 2, 6306L, "C6H13NO2", "Ile, I: sec-butyl side chain, two stereocentres.",
       paste("An isomer of leucine with a second stereocentre at C<sub>&beta;</sub> (2S,3S).",
             "Hydrophobic and &beta;-branched like valine.")),
    aa("proline", "L-Proline", 2, 145742L, "C5H9NO2", "Pro, P: the side chain closes a ring with the amine.",
       paste("A secondary amine; the ring fixes the backbone dihedral &phi; near",
             "&minus;65&deg;, so proline breaks helices and is common in turns and in",
             "collagen.")),
    aa("methionine", "L-Methionine", 2, 6137L, "C5H11NO2S", "Met, M: thioether side chain.",
       paste("Start of almost every protein (start codon AUG). Its sulfur is easily",
             "oxidised to the sulfoxide.")),
    aa("phenylalanine", "L-Phenylalanine", 3, 6140L, "C9H11NO2", "Phe, F: benzyl side chain.",
       paste("Hydrophobic and aromatic; the precursor of tyrosine. The phenyl ring takes part",
             "in &pi;-stacking inside proteins.")),
    aa("tyrosine", "L-Tyrosine", 3, 6057L, "C9H11NO3", "Tyr, Y: phenol side chain.",
       paste("The OH group can be phosphorylated (signalling) and forms hydrogen bonds;",
             "tyrosine absorbs near 275 nm and fluoresces.")),
    aa("tryptophan", "L-Tryptophan", 3, 6305L, "C11H12N2O2", "Trp, W: indole side chain.",
       paste("The largest amino acid, and the main source of protein UV absorption",
             "(280 nm) and fluorescence. Precursor of serotonin.")),
    aa("serine", "L-Serine", 4, 5951L, "C3H7NO3", "Ser, S: hydroxymethyl side chain.",
       paste("Polar; the OH is the nucleophile in serine proteases and a phosphorylation",
             "site.")),
    aa("threonine", "L-Threonine", 4, 6288L, "C4H9NO3", "Thr, T: secondary alcohol, two stereocentres.",
       "Polar and &beta;-branched (2S,3R); like serine, a phosphorylation site."),
    aa("cysteine", "L-Cysteine", 4, 5862L, "C3H7NO2S", "Cys, C: thiol side chain.",
       paste("Two cysteines form disulfide bridges that stabilise proteins. L-cysteine is",
             "(R), unlike the other L amino acids, because sulfur changes the CIP",
             "priorities.")),
    aa("asparagine", "L-Asparagine", 4, 6267L, "C4H8N2O3", "Asn, N: carboxamide side chain.",
       paste("Polar; the attachment site of N-linked sugars in glycoproteins. Hydrolysis",
             "of the amide gives aspartic acid.")),
    aa("glutamine", "L-Glutamine", 4, 5961L, "C5H10N2O3", "Gln, Q: carboxamide, one CH<sub>2</sub> longer.",
       "Polar; the most abundant free amino acid in blood and a nitrogen carrier."),
    aa("aspartic_acid", "L-Aspartic acid", 5, 5960L, "C4H7NO4", "Asp, D: carboxylic acid side chain.",
       paste("Neutral form shown; in proteins at pH 7 the side chain is a carboxylate",
             "(pK<sub>a</sub> about 3.9).")),
    aa("glutamic_acid", "L-Glutamic acid", 5, 33032L, "C5H9NO4", "Glu, E: carboxylic acid, one CH<sub>2</sub> longer.",
       paste("Neutral form shown (side-chain pK<sub>a</sub> about 4.1). Glutamate is the main",
             "excitatory neurotransmitter and gives the umami taste.")),
    aa("lysine", "L-Lysine", 6, 5962L, "C6H14N2O2", "Lys, K: aminobutyl side chain.",
       paste("Neutral form shown; in proteins the amine is protonated (pK<sub>a</sub> about",
             "10.5). Acetylation and methylation of lysines in histones regulate genes.")),
    aa("arginine", "L-Arginine", 6, 6322L, "C6H14N4O2", "Arg, R: guanidino side chain.",
       paste("The most basic side chain (pK<sub>a</sub> about 12.5; neutral form shown). The",
             "guanidinium group binds phosphates and carboxylates.")),
    aa("histidine", "L-Histidine", 6, 6274L, "C6H9N3O2", "His, H: imidazole side chain.",
       paste("Side-chain pK<sub>a</sub> about 6, so it switches charge near neutral pH: a",
             "proton shuttle in enzyme active sites and a metal ligand. Neutral tautomer as",
             "stored in PubChem (H on N&delta;1).")),
    aa("selenocysteine", "L-Selenocysteine", 7, 25076L, "C3H7NO2Se", "Sec, U: the 21st amino acid, selenium instead of sulfur.",
       paste("Encoded by a UGA stop codon with a special insertion element. Found in",
             "glutathione peroxidases and other redox enzymes; the selenol is more acidic",
             "and more reactive than a thiol."), smiles = "C([C@@H](C(=O)O)N)[SeH]"),
    aa("pyrrolysine", "L-Pyrrolysine", 7, 21873141L, "C12H21N3O3", "Pyl, O: the 22nd amino acid, lysine with a pyrroline ring.",
       paste("Found in some methanogenic archaea and bacteria (methylamine",
             "methyltransferases), encoded by UAG. Built from the SMILES with its natural",
             "configuration (2S; ring 2R,3R)."),
       smiles = "C[C@@H]1CC=N[C@H]1C(=O)NCCCC[C@H](N)C(=O)O", start = "smiles")
  )
  sp$category <- factor(sp$category, levels = bio_categories)
  sp
}
spec <- if (set == "molecules") spec_molecules() else spec_biomolecules()


# ---- symmetrisation --------------------------------------------------------
# Finds every orthogonal operation (rotation or improper rotation about the
# centroid) that maps the structure onto itself within `tol` (Angstrom), and
# replaces each atom by the average of its images; repeated until the
# geometry no longer changes. Group-agnostic: it needs no point-group tables.
# Linear molecules are projected onto their axis (and averaged with the
# inversion when it is a symmetry). Returns the coordinates and the largest
# displacement of an atom.
symmetrize_geometry <- function(X, el, tol = 0.05, iter = 10) {
  X0 <- X
  for (k in seq_len(iter)) {
    Xc <- sweep(X, 2, colMeans(X))
    ops <- symmetry_operations(Xc, el, tol)
    Xn <- matrix(0, nrow(X), 3)
    for (op in ops) Xn <- Xn + Xc[op$perm, , drop = FALSE] %*% op$R   # R^T x_perm(i), row form
    Xn <- Xn / length(ops)
    if (attr(ops, "linear")) {
      a <- attr(ops, "axis")
      Xn <- (Xn %*% a) %*% t(a)
    }
    done <- max(abs(Xn - Xc)) < 1e-10
    X <- Xn
    if (done) break
  }
  list(X = X, shift = sqrt(max(rowSums((X - sweep(X0, 2, colMeans(X0)))^2))),
       nops = length(ops))
}

symmetry_operations <- function(Xc, el, tol) {
  n <- nrow(Xc)
  maps <- function(R) {
    Y <- Xc %*% t(R)                       # images R x_i, as rows
    perm <- integer(n)
    for (i in seq_len(n)) {
      d <- sqrt(colSums((t(Xc) - Y[i, ])^2))
      d[el != el[i]] <- Inf
      j <- which.min(d)
      if (d[j] > tol) return(NULL)
      perm[i] <- j
    }
    if (anyDuplicated(perm)) return(NULL)
    list(R = R, perm = perm)               # R x_i = x_perm(i)
  }
  sv <- svd(Xc)
  if (n == 1 || sv$d[2] < tol) {           # linear (or one atom)
    a <- sv$v[, 1, drop = FALSE]
    inv <- maps(-diag(3))
    ops <- c(list(list(R = diag(3), perm = seq_len(n))), if (!is.null(inv)) list(inv))
    attr(ops, "linear") <- TRUE
    attr(ops, "axis") <- a
    return(ops)
  }
  r <- sqrt(rowSums(Xc^2))
  frame <- function(u, v) {
    e1 <- u / sqrt(sum(u^2))
    e2 <- v - sum(v * e1) * e1
    e2 <- e2 / sqrt(sum(e2^2))
    cbind(e1, e2, c(e1[2] * e2[3] - e1[3] * e2[2], e1[3] * e2[1] - e1[1] * e2[3],
                    e1[1] * e2[2] - e1[2] * e2[1]))
  }
  # reference atoms: a far from the centre, b far from the line of a
  a <- which.max(r)
  crs <- vapply(seq_len(n), function(j) {
    u <- Xc[a, ]; v <- Xc[j, ]
    sqrt(sum(c(u[2] * v[3] - u[3] * v[2], u[3] * v[1] - u[1] * v[3],
               u[1] * v[2] - u[2] * v[1])^2))
  }, 0)
  b <- which.max(crs)
  Fa <- frame(Xc[a, ], Xc[b, ])
  dab <- sqrt(sum((Xc[a, ] - Xc[b, ])^2))
  ca <- which(el == el[a] & abs(r - r[a]) < tol)
  cb <- which(el == el[b] & abs(r - r[b]) < tol)
  ops <- list()
  for (i in ca) for (j in cb) {
    if (i == j || abs(sqrt(sum((Xc[i, ] - Xc[j, ])^2)) - dab) > 2 * tol) next
    Fi <- frame(Xc[i, ], Xc[j, ])
    for (s in c(1, -1)) {
      R <- Fi %*% diag(c(1, 1, s)) %*% t(Fa)
      op <- maps(R)
      if (!is.null(op)) {
        dup <- any(vapply(ops, function(o) max(abs(o$R - R)) < 1e-6, NA))
        if (!dup) ops[[length(ops) + 1L]] <- op
      }
    }
  }
  attr(ops, "linear") <- FALSE
  ops
}

point_group <- function(m) {
  mol <- RPySCF::gto_M(atom = as_atom(m, digits = 10), basis = "sto-3g", symmetry = TRUE,
                       verbose = 0L)
  mol$topgroup
}

# Coordinates in PySCF's symmetry frame (origin and axes of detect_symm):
# the main axis along z, so that a calculation with symmetry = TRUE keeps
# the orientation
symmetry_frame <- function(m) {
  g <- reticulate::import("pyscf.symm.geom", convert = FALSE)
  atoms <- reticulate::r_to_py(lapply(seq_len(nrow(m)), function(i)
    list(m$symbol[i], c(m$x[i], m$y[i], m$z[i]))))
  r <- reticulate::py_to_r(g$detect_symm(atoms))
  Y <- sweep(xyz(m), 2, as.numeric(r[[2]])) %*% t(r[[3]])
  Y[abs(Y) < 1e-9] <- 0
  set_xyz(m, Y)
}

set_xyz <- function(m, X) {
  m$x <- X[, 1]; m$y <- X[, 2]; m$z <- X[, 3]
  m
}
xyz <- function(m) cbind(m$x, m$y, m$z)

# full-precision coordinates (Angstrom) of a PySCF Mole
opt_xyz <- function(mol) {
  reticulate::py_to_r(mol$atom_coords(unit = "Angstrom"))
}

# ---- 1. start geometries ---------------------------------------------------
ferrocene_start <- function() {
  rc <- 1.43 / (2 * sin(pi / 5)); rh <- rc + 1.08; h <- 1.66
  ang <- 2 * pi * (0:4) / 5
  sym <- c("Fe", rep("C", 10), rep("H", 10))
  x <- c(0, rc * cos(ang), rc * cos(ang), rh * cos(ang), rh * cos(ang))
  y <- c(0, rc * sin(ang), rc * sin(ang), rh * sin(ang), rh * sin(ang))
  z <- c(0, rep(h, 5), rep(-h, 5), rep(h, 5), rep(-h, 5))
  ring <- function(o) cbind(o + 1:5, o + c(2:5, 1))
  bonds <- rbind(data.frame(from = 1, to = 2:11, order = 1L),                   # Fe-C
                 data.frame(from = ring(1)[, 1], to = ring(1)[, 2], order = 4L), # aromatic
                 data.frame(from = ring(6)[, 1], to = ring(6)[, 2], order = 4L),
                 data.frame(from = 2:11, to = 12:21, order = 1L))
  molecule(sym, x, y, z, bonds = bonds, title = "Ferrocene")
}

sf6_start <- function() {
  d <- 1.58
  molecule(c("S", rep("F", 6)), c(0, d, -d, 0, 0, 0, 0), c(0, 0, 0, d, -d, 0, 0),
           c(0, 0, 0, 0, 0, d, -d), bonds = data.frame(from = 1, to = 2:7, order = 1L),
           title = "Sulfur hexafluoride")
}

# Cr(CO)6, octahedral: Cr-C 1.918, C-O 1.141 A (experimental)
crco6_start <- function() {
  d1 <- 1.918; d2 <- 1.918 + 1.141
  u <- rbind(c(1, 0, 0), c(-1, 0, 0), c(0, 1, 0), c(0, -1, 0), c(0, 0, 1), c(0, 0, -1))
  X <- rbind(c(0, 0, 0), u * d1, u * d2)
  # CO ligands as C(-)#O(+) with coordination bonds to Cr (V3000 bond type 9,
  # written as single bonds in V2000), so that the valences are standard
  molecule(c("Cr", rep("C", 6), rep("O", 6)), X[, 1], X[, 2], X[, 3],
           formal_charge = c(0L, rep(-1L, 6), rep(1L, 6)),
           bonds = rbind(data.frame(from = 2:7, to = 1, order = 9L),
                         data.frame(from = 2:7, to = 8:13, order = 3L)),
           title = "Chromium hexacarbonyl")
}

# Diatomics without a PubChem 3D record (salts and HI), at about r_e
diatomic_start <- function(a, b, d, title) {
  molecule(c(a, b), c(0, 0), c(0, 0), c(0, d),
           bonds = data.frame(from = 1, to = 2, order = 1L), title = title)
}
built <- list(
  ferrocene = function() ferrocene_start(),
  sulfur_hexafluoride = function() sf6_start(),        # RDKit has no type for hexavalent S
  chromium_hexacarbonyl = function() crco6_start(),
  lithium_hydride = function() diatomic_start("Li", "H", 1.60, "Lithium hydride"),
  lithium_fluoride = function() diatomic_start("Li", "F", 1.56, "Lithium fluoride"),
  hydrogen_iodide = function() diatomic_start("H", "I", 1.61, "Hydrogen iodide"))
built_source <- c(ferrocene = "built from ideal D5h parameters",
                  sulfur_hexafluoride = "built from ideal Oh parameters",
                  chromium_hexacarbonyl = "built from the experimental Oh geometry",
                  lithium_hydride = "built at 1.60 A", lithium_fluoride = "built at 1.56 A",
                  hydrogen_iodide = "built at 1.61 A")

# Dihedral i-j-k-l (degrees), and the same molecule with atoms `move`
# rotated about the j-k axis so that the dihedral becomes `angle`
dihedral <- function(X, i) {
  cr <- function(a, b) c(a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
  b1 <- X[i[2], ] - X[i[1], ]; b2 <- X[i[3], ] - X[i[2], ]; b3 <- X[i[4], ] - X[i[3], ]
  n1 <- cr(b1, b2); n2 <- cr(b2, b3); m1 <- cr(n1, b2 / sqrt(sum(b2^2)))
  atan2(sum(m1 * n2), sum(n1 * n2)) * 180 / pi
}
set_dihedral <- function(m, i, angle, move = i[4]) {
  X <- xyz(m)
  u <- X[i[3], ] - X[i[2], ]; u <- u / sqrt(sum(u^2))
  K <- matrix(c(0, u[3], -u[2], -u[3], 0, u[1], u[2], -u[1], 0), 3)
  rotate <- function(th) {
    R <- diag(3) + sin(th) * K + (1 - cos(th)) * K %*% K       # Rodrigues
    Y <- X
    Y[move, ] <- sweep(sweep(X[move, , drop = FALSE], 2, X[i[3], ]) %*% t(R), 2, -X[i[3], ])
    Y
  }
  th <- (angle - dihedral(X, i)) * pi / 180
  Y <- rotate(th)
  # the sense of the rotation relative to the dihedral convention
  if (abs(((dihedral(Y, i) - angle + 180) %% 360) - 180) > 1e-6) Y <- rotate(-th)
  stopifnot(abs(((dihedral(Y, i) - angle + 180) %% 360) - 180) < 1e-6)
  set_xyz(m, Y)
}

# RDKit 3D structure from a SMILES: MMFF, or UFF where MMFF has no
# parameters (e.g. selenium)
rdkit_start <- function(smiles) {
  for (ff in c("MMFF", "UFF")) {
    m <- tryCatch(suppressWarnings(smiles_molecule(smiles, forcefield = ff)), error = function(e) NULL)
    if (!is.null(m)) {
      attr(m, "source") <- sprintf("RDKit (%s) from SMILES %s", ff, smiles)
      return(m)
    }
  }
  stop("no RDKit structure for ", smiles)
}

start_file <- function(name) file.path(cache, paste0("start_", name, ".sdf"))
for (k in seq_len(nrow(spec))) {
  sp <- spec[k, ]
  f <- start_file(sp$name)
  if (file.exists(f)) next
  src <- NULL
  m <- NULL
  if (sp$name %in% names(built)) {
    m <- built[[sp$name]](); src <- built_source[[sp$name]]
  } else if (identical(sp$start, "smiles")) {
    # PubChem's record is another tautomer or has no stereochemistry
    m <- rdkit_start(sp$smiles); src <- attr(m, "source")
  } else {
    m <- tryCatch(pubchem_molecule(sp$cid, namespace = "cid"),
                  pubchem_error = function(e) NULL)
    if (!is.null(m)) src <- sprintf("PubChem CID %d 3D conformer", sp$cid)
    else {
      m <- rdkit_start(sp$smiles); src <- attr(m, "source")
    }
  }
  if (sp$name == "ethanol") {
    # PubChem's conformer is gauche; the trans conformer (Cs) has
    # C-C-O-H = 180 degrees (atoms C3, C2, O1, H9 of CID 702)
    stopifnot(identical(m$symbol[c(3, 2, 1, 9)], c("C", "C", "O", "H")))
    m <- set_dihedral(m, c(3, 2, 1, 9), 180)
    src <- paste0(src, ", O-H rotated to the trans conformer")
  }
  if (sp$name == "urea") {
    # PubChem's conformer is planar, which is a saddle point (two imaginary
    # frequencies at B3LYP/6-31G*): the hydrogens of one NH2 are moved 0.2 A
    # above the plane and those of the other below it (C2 pattern)
    X <- xyz(m); h <- which(m$symbol == "H"); n <- which(m$symbol == "N")
    nrm <- eigen(crossprod(sweep(X, 2, colMeans(X))), symmetric = TRUE)$vectors[, 3]
    near <- vapply(h, function(i) n[which.min(colSums((t(X[n, ]) - X[i, ])^2))], 0)
    X[h, ] <- X[h, ] + outer(ifelse(near == n[1], 0.2, -0.2), nrm)
    m <- set_xyz(m, X)
    src <- paste0(src, ", NH2 hydrogens bent out of the plane (C2)")
  }
  attr(m, "properties") <- list(SOURCE = src)
  attr(m, "title") <- sp$title
  write_sdf(m, file = f, properties = TRUE, version = "V3000")
  cat(sprintf("start %-20s %s\n", sp$name, src))
}

# PubChem identifiers and SMILES (one request)
meta_file <- file.path(cache, "pubchem.csv")
if (!file.exists(meta_file) ||
    !all(spec$cid %in% utils::read.csv(meta_file, stringsAsFactors = FALSE)$CID)) {
  p <- pubchem_property(spec$cid, c("MolecularFormula", "SMILES", "IUPACName", "Title"))
  utils::write.csv(p, meta_file, row.names = FALSE)
}
pc <- utils::read.csv(meta_file, stringsAsFactors = FALSE)
bad <- spec$formula != pc$MolecularFormula[match(spec$cid, pc$CID)]
if (any(bad)) stop("PubChem formula differs for: ", paste(spec$name[bad], collapse = ", "))

# ---- 2. optimisation ------------------------------------------------------
t0 <- Sys.time()
for (k in seq_len(nrow(spec))) {
  sp <- spec[k, ]
  f <- file.path(cache, paste0("opt_", sp$name, ".sdf"))
  if (file.exists(f)) next
  if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > budget) {
    cat("budget used; rerun to continue\n"); break
  }
  m <- read_sdf(start_file(sp$name))
  s0 <- symmetrize_geometry(xyz(m), m$symbol)
  m <- set_xyz(m, s0$X)
  gargs <- list(atom = as_atom(m, digits = 10), basis = sp$basis, charge = sp$charge,
                spin = sp$spin, verbose = 0L)
  if (!is.na(sp$ecp)) gargs$ecp <- stats::setNames(list(sp$ecp), "I")
  mol <- do.call(RPySCF::gto_M, gargs)
  mf <- if (sp$spin == 0) RPySCF::dft_RKS(mol) else RPySCF::dft_UKS(mol)
  mf$xc <- method$xc
  mf <- mf$density_fit()
  t1 <- Sys.time()
  opt <- geomopt_trajectory(mf, maxsteps = 60)
  dt <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
  mo <- set_xyz(m, opt_xyz(opt$mol))
  pr <- attr(m, "properties")
  pr$OPT_STEPS <- length(opt$energy)
  pr$OPT_CONVERGED <- opt$converged
  pr$OPT_ENERGY <- sprintf("%.8f", utils::tail(opt$energy, 1))
  pr$OPT_SECONDS <- sprintf("%.1f", dt)
  attr(mo, "properties") <- pr
  write_sdf(mo, file = f, properties = TRUE, version = "V3000")
  cat(sprintf("opt   %-20s %3d steps %6.1f s converged=%s E=%s\n", sp$name,
              length(opt$energy), dt, opt$converged, pr$OPT_ENERGY))
}
left <- spec$name[!file.exists(file.path(cache, paste0("opt_", spec$name, ".sdf")))]
if (length(left)) {
  cat("not yet optimised:", paste(left, collapse = ", "), "\n")
  quit(save = "no", status = 0)
}

# ---- 3. symmetrise and write the library ---------------------------------
pyscf_version <- reticulate::import("pyscf")$`__version__`
lib <- list()
report <- list()
for (k in seq_len(nrow(spec))) {
  sp <- spec[k, ]
  m <- read_sdf(file.path(cache, paste0("opt_", sp$name, ".sdf")))
  pr <- attr(m, "properties")
  s <- symmetrize_geometry(xyz(m), m$symbol)
  m <- symmetry_frame(set_xyz(m, s$X))
  pg <- point_group(m)
  if (!is.na(sp$point_group) && pg != sp$point_group) {
    warning(sprintf("%s: point group %s, expected %s", sp$name, pg, sp$point_group),
            call. = FALSE)
  }
  smiles <- if (!is.na(sp$start)) sp$smiles else pc$SMILES[match(sp$cid, pc$CID)]
  attr(m, "title") <- sp$title
  attr(m, "properties") <- list(
    NAME = sp$name, CATEGORY = as.character(sp$category), FORMULA = sp$formula,
    PUBCHEM_CID = sp$cid, SMILES = smiles, CHARGE = sp$charge, SPIN = sp$spin,
    POINT_GROUP = pg, CAPTION = sp$caption, DESCRIPTION = sp$description,
    GEOMETRY = sprintf("%s/%s (PySCF %s, density fitting, geomeTRIC), symmetrised to %s; start: %s",
                       toupper(method$xc),
                       if (is.na(sp$ecp)) toupper(sub("g", "G", sp$basis)) else "def2-SVP with the def2 ECP",
                       pyscf_version, pg, pr$SOURCE),
    ENERGY = pr$OPT_ENERGY)
  lib[[sp$name]] <- m
  report[[k]] <- data.frame(name = sp$name, atoms = nrow(m), point_group = pg,
                            expected = sp$point_group, sym_shift = signif(s$shift, 2),
                            steps = pr$OPT_STEPS, seconds = pr$OPT_SECONDS,
                            converged = pr$OPT_CONVERGED, source = pr$SOURCE)
}
report <- do.call(rbind, report)
print(report, row.names = FALSE)
utils::write.csv(report, file.path(cache, "report.csv"), row.names = FALSE)
write_molecule_library(lib, out_file)
cat("wrote", out_file, "with", length(lib), "molecules\n")
