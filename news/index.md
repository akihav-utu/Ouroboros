# Changelog

## Ouroboros 0.1.0

![Three themes of Ouroboros, drawn by the package: the delocalised pi
orbital of benzene, biotin in the streptavidin pocket coloured by its
electrostatic potential, and
graphite](https://raw.githubusercontent.com/akihav-utu/Ouroboros/v0.1.0/man/figures/news-banner.png)

Three themes of Ouroboros, drawn by the package: the delocalised pi
orbital of benzene, biotin in the streptavidin pocket coloured by its
electrostatic potential, and graphite

First public release.

### Motivation

‘RPySCF’ brings the quantum chemistry of ‘PySCF’ into R (first public
release, [RPySCF 0.1.0](https://github.com/akihav-utu/RPySCF/releases));
Ouroboros complements it with what comes after a calculation: looking at
the results. It provides interactive 3-D graphics of molecules,
orbitals, densities, potentials and vibrations (through ‘NGLVieweR’ and
the ‘NGL’ viewer), 2-D plots as static ‘ggplot2’ figures or interactive
‘plotly’ widgets, bundled functions for frequent tasks with ‘PySCF’
results, and import and export of structures and data from files and
public databases. A large part of the package does not depend on
‘RPySCF’ at all: the viewer, the file formats, the database clients, the
crystal and protein tools work with structures from any source, and cube
and molden files from other quantum chemistry programs are read as well.

The name refers to Kekule’s dream of a snake biting its tail, which led
him to the ring structure of benzene; the logo shows benzene’s
delocalised pi orbital. How Ouroboros grew out of a picture of that
orbital first drawn in 2002 is told in [The history of
Ouroboros](https://akihav-utu.github.io/Ouroboros/articles/history.html).

### Interactive 3-D graphics

- [`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md)
  draws a molecule, a file or a ‘PySCF’ result; layers are added with
  the pipe:
  [`addOrbital()`](https://akihav-utu.github.io/Ouroboros/reference/addOrbital.md),
  [`addCube()`](https://akihav-utu.github.io/Ouroboros/reference/addCube.md),
  [`addDensity()`](https://akihav-utu.github.io/Ouroboros/reference/addOrbital.md),
  [`addMep()`](https://akihav-utu.github.io/Ouroboros/reference/addMep.md)
  (electrostatic potential on a density surface),
  [`addAtomValues()`](https://akihav-utu.github.io/Ouroboros/reference/addAtomValues.md)
  (charges and spin populations),
  [`addDipole()`](https://akihav-utu.github.io/Ouroboros/reference/addDipole.md),
  [`addHydrogenBonds()`](https://akihav-utu.github.io/Ouroboros/reference/addHydrogenBonds.md),
  [`addContours()`](https://akihav-utu.github.io/Ouroboros/reference/addContours.md),
  [`addFieldArrows()`](https://akihav-utu.github.io/Ouroboros/reference/addFieldArrows.md)
  and
  [`addPointCharges()`](https://akihav-utu.github.io/Ouroboros/reference/addPointCharges.md).
- Animations:
  [`addTrajectory()`](https://akihav-utu.github.io/Ouroboros/reference/addTrajectory.md)
  (geometry optimisations) and
  [`addNormalMode()`](https://akihav-utu.github.io/Ouroboros/reference/normal_mode_frames.md)
  (vibrations),
  [`normal_mode_gallery()`](https://akihav-utu.github.io/Ouroboros/reference/normal_mode_gallery.md).
- Controls in the viewer: axis-locked and in-plane rotation and view
  reset
  ([`setControls()`](https://akihav-utu.github.io/Ouroboros/reference/setControls.md)),
  show/hide and style buttons
  ([`addVisibilityToggle()`](https://akihav-utu.github.io/Ouroboros/reference/addVisibilityToggle.md),
  [`addStyleToggle()`](https://akihav-utu.github.io/Ouroboros/reference/addStyleToggle.md),
  [`addBondOrderToggle()`](https://akihav-utu.github.io/Ouroboros/reference/addBondOrderToggle.md),
  [`addSignToggle()`](https://akihav-utu.github.io/Ouroboros/reference/addSignToggle.md),
  [`addColorScaleToggle()`](https://akihav-utu.github.io/Ouroboros/reference/addColorScaleToggle.md)),
  an orbital chooser
  ([`orbitalGadget()`](https://akihav-utu.github.io/Ouroboros/reference/orbitalGadget.md)).
- Galleries: one viewer for many views, with a picture grid to switch
  between them
  ([`NGLVieweR_gallery()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_gallery.md),
  [`NGLVieweR_library()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_library.md));
  [`save_html_page()`](https://akihav-utu.github.io/Ouroboros/reference/save_html_page.md)
  writes self-contained pages.
- Views: an object-aware starting view (`view`, `tilt`, `rotate`, `fill`
  of
  [`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md)),
  which can also be given as a view basis of one’s own.
- Surface themes and materials
  ([`surface_theme()`](https://akihav-utu.github.io/Ouroboros/reference/ngl_material.md),
  [`ngl_material()`](https://akihav-utu.github.io/Ouroboros/reference/ngl_material.md))
  and colour scales
  ([`color_scale()`](https://akihav-utu.github.io/Ouroboros/reference/color_scale.md),
  [`mep_colors()`](https://akihav-utu.github.io/Ouroboros/reference/mep_colors.md)).

### 2-D plots

Every plot is a ‘ggplot2’ object, or an interactive ‘plotly’ widget with
`interactive = TRUE` (default `getOption("Ouroboros.interactive")`):
orbital energy levels and molecular orbital diagrams with fragment
orbitals
([`plot_mo_levels()`](https://akihav-utu.github.io/Ouroboros/reference/plot_mo_levels.md),
[`plot_mo_diagram()`](https://akihav-utu.github.io/Ouroboros/reference/plot_mo_diagram.md)),
SCF and geometry-optimisation histories, IR and Raman spectra, UV-Vis
spectra, potential energy scans, method comparisons, energy
decompositions, Jacob’s ladder of density functionals, basis-set
exponents and radial functions, band structures, densities of states and
equations of state, protein fluctuations and binding-site interaction
energies.

### Frequent tasks with ‘PySCF’ results (need ‘RPySCF’)

- Orbitals, densities and potentials as cube files
  ([`orbital_cube()`](https://akihav-utu.github.io/Ouroboros/reference/orbital_cube.md),
  [`density_cube()`](https://akihav-utu.github.io/Ouroboros/reference/density_cube.md),
  [`density_difference()`](https://akihav-utu.github.io/Ouroboros/reference/density_difference.md),
  [`mep_points()`](https://akihav-utu.github.io/Ouroboros/reference/mep_points.md),
  [`electric_field()`](https://akihav-utu.github.io/Ouroboros/reference/electric_field.md)),
  molden files
  ([`molden_from_scf()`](https://akihav-utu.github.io/Ouroboros/reference/molden_from_scf.md)).
- Tables of orbitals, charges and excitations
  ([`mo_table()`](https://akihav-utu.github.io/Ouroboros/reference/mo_table.md),
  [`atomic_charges()`](https://akihav-utu.github.io/Ouroboros/reference/atomic_charges.md),
  [`esp_charges()`](https://akihav-utu.github.io/Ouroboros/reference/esp_charges.md),
  [`excitation_table()`](https://akihav-utu.github.io/Ouroboros/reference/excitation_table.md),
  [`td_spectrum()`](https://akihav-utu.github.io/Ouroboros/reference/td_spectrum.md)),
  vibrations with IR intensities and Raman activities
  ([`harmonic_analysis()`](https://akihav-utu.github.io/Ouroboros/reference/harmonic_analysis.md),
  [`vibrational_intensities()`](https://akihav-utu.github.io/Ouroboros/reference/vibrational_intensities.md),
  [`vib_spectrum()`](https://akihav-utu.github.io/Ouroboros/reference/vib_spectrum.md)),
  geometry optimisation trajectories
  ([`geomopt_trajectory()`](https://akihav-utu.github.io/Ouroboros/reference/geomopt_trajectory.md)),
  energy decompositions, diatomic constants and complete-basis-set
  extrapolation
  ([`cbs_extrapolate()`](https://akihav-utu.github.io/Ouroboros/reference/cbs_extrapolate.md)).
- Periodic calculations:
  [`pyscf_cell()`](https://akihav-utu.github.io/Ouroboros/reference/pyscf_cell.md),
  k-point paths and Brillouin zones, band structures, densities of
  states, equation-of-state fits.
- Quantum chemistry on proteins: binding-site fragments with
  counterpoise-corrected interaction energies
  ([`interaction_energies()`](https://akihav-utu.github.io/Ouroboros/reference/interaction_energies.md)),
  protein point charges for QM/MM embedding
  ([`protein_charges()`](https://akihav-utu.github.io/Ouroboros/reference/protein_charges.md))
  and excitation densities.

### Import and export

- File formats: SDF (V2000 and V3000), XYZ, PDB, mol2, CIF, cube and
  molden (`read_*()` / `write_*()`,
  [`molden_load()`](https://akihav-utu.github.io/Ouroboros/reference/molden_load.md)).
  Cube files of other programs can be drawn directly
  ([`addCube()`](https://akihav-utu.github.io/Ouroboros/reference/addCube.md)),
  and a density and a potential cube give an electrostatic potential
  surface (`addMep(density =, potential =)`).
- PubChem: search, identifiers, properties, synonyms, 3-D conformers
  ([`pubchem_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_cids.md),
  [`pubchem_search()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_synonyms.md),
  …).
- Molecules from SMILES and InChI with ‘RDKit’
  ([`smiles_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/smiles_molecule.md),
  [`inchi_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/inchi_molecule.md)),
  bond orders from geometries
  ([`guess_bond_orders()`](https://akihav-utu.github.io/Ouroboros/reference/guess_bond_orders.md)).
- Proteins from UniProt, the RCSB Protein Data Bank and the AlphaFold
  Protein Structure Database
  ([`uniprot_search()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md),
  [`rcsb_structure()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md),
  [`alphafold_structure()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md)),
  ligands from the Chemical Component Dictionary
  ([`rcsb_chem_comp()`](https://akihav-utu.github.io/Ouroboros/reference/rcsb_chem_comp.md)).
- Crystal structures from the Crystallography Open Database
  ([`cod_search()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md),
  [`cod_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md),
  [`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md)).

### Ready-made data

- Two molecule libraries,
  [`molecule_library()`](https://akihav-utu.github.io/Ouroboros/reference/molecule_library.md):
  40 small molecules and 28 biomolecules (nucleobases and amino acids),
  with B3LYP/6-31G\* geometries (def2-SVP for HI), browsable as
  galleries.
- Crystal structures from the COD (11 CIF files: molecular, ionic,
  network and metallic crystals, and semiconductors), with cohesive and
  lattice energies of 10 of them from periodic PBE calculations.
- The Chemical Component Dictionary entries of the 20 standard amino
  acids and two protein structures, so that the examples work without a
  network connection.

### Themes

- Small molecules: orbitals, densities, electrostatic potentials,
  vibrations, spectra and hydrogen-bonded complexes such as DNA base
  pairs.
- Proteins: structures from the databases, elastic network normal modes
  ([`anm_modes()`](https://akihav-utu.github.io/Ouroboros/reference/anm_modes.md)),
  superposition
  ([`align_structures()`](https://akihav-utu.github.io/Ouroboros/reference/align_structures.md)),
  binding sites cut out for quantum chemistry
  ([`binding_site()`](https://akihav-utu.github.io/Ouroboros/reference/binding_site.md)),
  and a ligand in its pocket.
- Crystals: unit cells, supercells and primitive cells, dopants, and
  periodic DFT.

### Vignettes

- “Getting started with Ouroboros”.
- Quarto vignettes on Hartree-Fock, electron correlation beyond
  Hartree-Fock, density functional theory, basis sets, crystals with
  periodic boundaries, and proteins. They show the methods of quantum
  chemistry with worked examples and interactive figures. Installed
  packages carry the text and code; the full pages with all results are
  on the package website.

### Demos

- Eight demos, listed by `demo(package = "Ouroboros")`: galleries of
  hydrogen-like s to g orbitals and of hybrid orbitals (no PySCF
  needed), the pi orbitals and all 30 vibrations of benzene with their
  IR and Raman spectra, the orbitals of water, the surface themes, the
  colour scales of the electrostatic potential, the viewer controls, and
  crystal structures from the COD with their cohesive and lattice
  energies. Each demo writes its page to a temporary folder and opens it
  in the browser.

### Requirements

- R (\>= 4.1) and ‘NGLVieweR’. ‘ggplot2’ and ‘plotly’ for plots.
- [RPySCF](https://github.com/akihav-utu/RPySCF) (\>= 0.1.0, with Python
  and ‘PySCF’) for the calculations; optional Python packages for some
  functions: ‘RDKit’ (SMILES, InChI, bond orders), ‘geomeTRIC’ (geometry
  optimisation), ‘spglib’ (space groups), ‘OpenMM’ (protein point
  charges) and ‘dftd4’ (dispersion corrections).

### Development and use of AI

Ouroboros was co-created with Claude Science, an AI research assistant
by Anthropic. The author set the goals, the choice of topics and
examples, the design and naming rules and the look of the figures,
reviewed the results and guided the debugging. Claude Science wrote the
code, the help pages, the tests and the vignettes, ran the calculations
and the package checks, and checked the results against references.

### Author

Ouroboros is a hobby project of the author, Aki Havulinna. It is not
affiliated with or endorsed by the developers of ‘PySCF’, ‘NGL’ or
‘NGLVieweR’.
