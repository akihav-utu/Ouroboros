# Ouroboros

Molecular visualisation in R for quantum chemistry results from
[RPySCF](https://github.com/akihav-utu/RPySCF) (the R interface to
[PySCF](https://pyscf.org)) and other programs, built on
[NGLVieweR](https://cran.r-project.org/package=NGLVieweR) (the R
htmlwidget for the NGL viewer).

Version 0.1.0 is the first public release: see the [release
notes](https://akihav-utu.github.io/Ouroboros/NEWS.md) and [the history
of
Ouroboros](https://akihav-utu.github.io/Ouroboros/articles/history.html).

## Installation

Ouroboros needs R (\>= 4.1). For calculations with PySCF it uses
[RPySCF](https://github.com/akihav-utu/RPySCF); install that first (it
sets up Python and PySCF itself when it is first loaded). The viewer,
the file formats, the databases and the crystal and protein tools work
without it.

``` r

# 1. From GitHub, with remotes
install.packages("remotes")
remotes::install_github("akihav-utu/RPySCF")
remotes::install_github("akihav-utu/Ouroboros")

# 2. From GitHub, with pak
install.packages("pak")
pak::pak(c("akihav-utu/RPySCF", "akihav-utu/Ouroboros"))

# 3. From a source tarball (e.g. Ouroboros_0.1.0.tar.gz from a release)
install.packages("Ouroboros_0.1.0.tar.gz", repos = NULL, type = "source")
```

These installs do not build the full vignettes; they are on the [package
website](https://akihav-utu.github.io/Ouroboros/). The demos are listed
by `demo(package = "Ouroboros")`, e.g.
`demo("atomic_orbitals", package = "Ouroboros")` (no PySCF needed).

## Usage

``` r

library(RPySCF)
library(Ouroboros)

# A structure from PubChem, a PySCF calculation, the HOMO as isosurfaces
caffeine <- pubchem_molecule("caffeine")          # CID 2519, 3-D SDF
mol <- gto_M(atom = as_atom(caffeine), basis = "sto-3g", verbose = 0)
mf <- scf_RHF(mol)
mf$kernel()

NGLVieweR_mole(caffeine) |>
  addOrbital(mf, "HOMO", isolevel = 0.04) |>
  NGLVieweR::stageParameters(backgroundColor = "white")

# Densities, charges, the electrostatic potential
NGLVieweR_mole(mf) |> addDensity(mf, isolevel = 0.1)
NGLVieweR_mole(mf) |> addAtomValues(atomic_charges(mf, "meta_lowdin"))
NGLVieweR_mole(mf) |> addMep(mf)

# Vibrations and geometry optimisation as animations
opt <- geomopt_trajectory(mf)                     # needs geomeTRIC
NGLVieweR_mole(opt$frames[[1]], representation = NULL) |> addTrajectory(opt)
NGLVieweR_mole(mf) |> addNormalMode(scf_RHF(opt$mol), mode = 1)

# Any cube or molden file (also from other programs)
NGLVieweR_mole("orbital.cube") |> addCube("orbital.cube", isolevel = 0.03)
orbitals <- molden_load("orca.molden")
NGLVieweR_mole(orbitals) |> addOrbital(orbitals, "LUMO")

# A structure from SMILES (needs RDKit), e.g. when PubChem stores another tautomer
iso <- smiles_molecule("O=C1Nc2ccccc2/C1=C1\\C(=O)Nc2ccccc21", title = "isoindigo")

# Proteins: UniProt, RCSB PDB and AlphaFold DB
hb <- uniprot_structure("P69905")                       # best PDB entry
af <- uniprot_structure("P69905", source = "alphafold")  # AlphaFold model
NGLVieweR_structure(af)                                  # coloured by pLDDT

# Protein dynamics, comparison and binding sites (streptavidin with biotin)
sav <- rcsb_structure("3RY2")
anm <- anm_modes(sav)                                    # elastic network modes
NGLVieweR_structure(sav, representation = NULL) |> addNormalMode(anm, mode = 1)
al <- align_structures(rcsb_structure("1STP"), sav)      # Calpha superposition
NGLVieweR_structure(sav, color = "lightgrey") |> addStructure(al, color = "deviation")
site <- binding_site(sav, "BTN", cutoff = 4)             # H added, capped, charge -2
NGLVieweR_structure(sav) |> addBindingSite(site)
mol <- gto_M(atom = as_atom(site), charge = attr(site, "charge"), basis = "sto-3g")

# Quantum chemistry on proteins
ie <- interaction_energies(site, residues = c("SER27:A", "TRP79:A"))  # B3LYP-D4, counterpoise
plot_interactions(ie)
NGLVieweR_structure(sav) |> addBindingSite(site, values = ie)
gfp <- rcsb_structure("1EMA")
qm <- binding_site(gfp, "CRO", cutoff = 0, deprotonate = "OH", cap = "CH3")  # chromophore
mm <- protein_charges(gfp, exclude = qm)                 # Amber ff14SB point charges
mf <- dft_RKS(gto_M(atom = as_atom(qm), charge = attr(qm, "charge"), basis = "6-31g"))
mf$xc <- "camb3lyp"
mf <- qmmm_mm_charge(mf, as.matrix(mm[c("x", "y", "z")]), mm$charge, unit = "Angstrom")
mf$kernel(); td <- mf$TDA(); td$kernel()
NGLVieweR_structure(gfp) |> addBindingSite(qm) |> addExcitationDensity(td, state = 1)

# Base pairs: hydrogen bonds, density shift and fields (tools/demo_base_pairs.R)
gc <- read_xyz("gc_pair_jsch2005.xyz")                  # JSCH-2005 G.C pair (begdb.org)
fr <- molecule_fragments(gc)                             # cytosine, guanine
hydrogen_bonds(gc, between = fr)                         # N-H...O/N lengths and angles
gc <- align_molecule(gc, dna_pair)                       # onto a 1BNA base pair (graph match)
NGLVieweR_mole(gc) |> addHydrogenBonds(gc) |>            # black/white dashes, H...A labels
  addDensityDifference(mf_pair, list(mf_c, mf_g))        # rho(pair) - rho(C) - rho(G)
mp <- mep_plane(mf_g, gc)                                # V of guanine alone in the pair plane
NGLVieweR_mole(gc) |> addContours(mp, levels = c(-40, -20, 20, 40) / 627.5) |>
  addFieldLines(field_lines(mp))                         # equipotentials + field lines
NGLVieweR_structure(dna, param = list(opacity = 0.12, depthWrite = FALSE)) |>
  addVisibilityToggle("DNA", structure = 1)              # faint frame with a show/hide button

# Vibrations: all 30 modes of benzene as an animated gallery (demo("benzene_modes"))
freqs <- harmonic_analysis(mf)                           # PySCF analytic Hessian
NGLVieweR_mole(benzene) |> addNormalMode(mf, freqs, mode = 7)

# Materials and surface themes (NGL has no refraction: "glass" is transparent and glossy)
NGLVieweR_mole(caffeine, material = "glossy") |>
  addOrbital(mf, "HOMO", theme = "cobalt_ruby") |>     # cobalt blue / ruby red glass
  NGLVieweR::stageParameters(lightIntensity = 1.5, ambientIntensity = 0.2)
NGLVieweR_structure(hb, material = "glass")
ngl_materials(); surface_themes()

# Plots and an interactive orbital viewer
plot_mo_levels(mf)
orbitalGadget(mf)

# Export
write_sdf(caffeine, "caffeine.sdf")
write_xyz(mf, "caffeine.xyz")
molden_from_scf(mf, "caffeine.molden")
```

The widgets are ordinary NGLVieweR widgets, so all NGLVieweR functions
can be piped after them. Orbital and atom numbers are R column/row
numbers (1-based);
[`orbital_index()`](https://akihav-utu.github.io/Ouroboros/reference/orbital_index.md)
translates names such as `"HOMO-1"` or `"LUMO"`.

## Scope

- Molecular structures from a PySCF `Mole`, SDF/MOL (V2000, V3000), XYZ,
  PDB, molden or cube files, or PubChem (PUG REST: names, SMILES, InChI,
  properties, synonyms, conformers, similarity and substructure
  searches); export to SDF, XYZ, PDB, cube and molden. 3-D structures
  from SMILES with RDKit.
- Protein structures from the RCSB PDB and AlphaFold DB, found through
  UniProt (search, entries, PDB cross-references), shown as cartoons
  with ligands; AlphaFold models coloured by pLDDT. Elastic network
  normal modes (ANM) as animations and against B-factors; superposition
  of structures (e.g. PDB vs AlphaFold) coloured by deviation; binding
  sites cut out for quantum chemistry, with hydrogens, protonation
  states, caps and charges from the wwPDB Chemical Component Dictionary.
- Quantum chemistry on proteins: counterpoise-corrected ligand-residue
  interaction energies (DFT with D4 dispersion), protein point charges
  (Amber ff14SB) for QM/MM with PySCF, the protein’s electrostatic
  potential on a ligand surface, and difference and transition densities
  of excited states.
- Molecular orbitals, total and spin densities, and the electrostatic
  potential on a density surface (cube files from `pyscf.tools.cubegen`
  or other programs).
- Per-atom values (Mulliken or meta-Lowdin charges, spin populations) as
  colours and labels; ghost atoms.
- Trajectories: geometry optimisations and normal modes.
- Plots with ggplot2: orbital energy levels, SCF convergence, TDDFT
  spectra.
- A Shiny gadget for exploring orbitals.

See the vignette
[`vignette("getting-started", package = "Ouroboros")`](https://akihav-utu.github.io/Ouroboros/articles/getting-started.md).

Ouroboros sets NGL’s near clipping distance to 0, so that zooming in
does not cut away the front of small molecules.

## Optional Python packages

[`geomopt_trajectory()`](https://akihav-utu.github.io/Ouroboros/reference/geomopt_trajectory.md)
needs geomeTRIC (Python package `geometric`), which is not installed
with PySCF. With reticulate’s managed environment (the default when
`RETICULATE_PYTHON` is not set) run
`reticulate::py_require("geometric")`; with your own Python (conda or
virtualenv) install it there (`pip install geometric` or
`conda install -c conda-forge geometric`) and restart R.
[`interaction_energies()`](https://akihav-utu.github.io/Ouroboros/reference/interaction_energies.md)
adds D4 dispersion with the Python package `dftd4`, and
[`protein_charges()`](https://akihav-utu.github.io/Ouroboros/reference/protein_charges.md)
reads the Amber ff14SB charges from OpenMM (Python package `openmm`);
install them the same way. (Ouroboros uses `dftd4` rather than PySCF’s
`pyscf-dispersion` plugin: version 1.0.0 of the plugin did not load with
NumPy 2 and, being imported by PySCF itself, stopped PySCF from
importing.)
[`smiles_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/smiles_molecule.md)
needs RDKit (Python package `rdkit`), installed the same way
(`reticulate::py_require("rdkit")`, `pip install rdkit` or
`conda install -c conda-forge rdkit`).

## Citing

See `citation("Ouroboros")`: the NGL viewer (Rose et al., Bioinformatics
2018, <doi:10.1093/bioinformatics/bty419>; Rose and Hildebrand, Nucleic
Acids Res. 2015, <doi:10.1093/nar/gkv402>), NGLVieweR, and for PubChem
data Kim et al., Nucleic Acids Res. 2025 (<doi:10.1093/nar/gkae1059>)
and 2015 (<doi:10.1093/nar/gkv396>). Protein structures: UniProt
(Nucleic Acids Res. 2025, <doi:10.1093/nar/gkae1010>), the PDB (Berman
et al., Nucleic Acids Res. 2000, <doi:10.1093/nar/28.1.235>) and
AlphaFold DB (Varadi et al., Nucleic Acids Res. 2024,
<doi:10.1093/nar/gkad1011>); SMILES embedding: RDKit
(<https://www.rdkit.org>). Results computed with PySCF should also cite
PySCF (`citation("RPySCF")`).

## Development

Build and check from the package root:

``` sh
Rscript -e 'roxygen2::roxygenise()'
R CMD build --user="Aki Havulinna" .
R CMD check Ouroboros_*.tar.gz -o check
```

## Authors

Aki Havulinna <aki.havulinna@utu.fi> (maintainer, author).

Use of AI: This package was co-created with Claude Science.
