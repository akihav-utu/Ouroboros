# Ouroboros 0.1.0

![Three themes of Ouroboros, drawn by the package: the delocalised pi orbital of benzene, biotin in the streptavidin pocket coloured by its electrostatic potential, and graphite](https://raw.githubusercontent.com/akihav-utu/Ouroboros/v0.1.0/man/figures/news-banner.png)

First public release.

## Motivation

'RPySCF' brings the quantum chemistry of 'PySCF' into R (first public
release, [RPySCF 0.1.0](https://github.com/akihav-utu/RPySCF/releases));
Ouroboros complements it with what comes after a calculation: looking at the
results. It provides interactive 3-D graphics of molecules, orbitals,
densities, potentials and vibrations (through 'NGLVieweR' and the 'NGL'
viewer), 2-D plots as static 'ggplot2' figures or interactive 'plotly'
widgets, bundled functions for frequent tasks with 'PySCF' results, and
import and export of structures and data from files and public databases.
A large part of the package does not depend on 'RPySCF' at all: the viewer,
the file formats, the database clients, the crystal and protein tools work
with structures from any source, and cube and molden files from other
quantum chemistry programs are read as well.

The name refers to Kekule's dream of a snake biting its tail, which led
him to the ring structure of benzene; the logo shows benzene's delocalised
pi orbital.
How Ouroboros grew out of a picture of that orbital first drawn in 2002
is told in [The history of Ouroboros](https://akihav-utu.github.io/Ouroboros/articles/history.html).

## Interactive 3-D graphics

* `NGLVieweR_mole()` draws a molecule, a file or a 'PySCF' result; layers
  are added with the pipe: `addOrbital()`, `addCube()`, `addDensity()`,
  `addMep()` (electrostatic potential on a density surface),
  `addAtomValues()` (charges and spin populations), `addDipole()`,
  `addHydrogenBonds()`, `addContours()`, `addFieldArrows()` and
  `addPointCharges()`.
* Animations: `addTrajectory()` (geometry optimisations) and
  `addNormalMode()` (vibrations), `normal_mode_gallery()`.
* Controls in the viewer: axis-locked and in-plane rotation and view reset
  (`setControls()`), show/hide and style buttons (`addVisibilityToggle()`,
  `addStyleToggle()`, `addBondOrderToggle()`, `addSignToggle()`,
  `addColorScaleToggle()`), an orbital chooser (`orbitalGadget()`).
* Galleries: one viewer for many views, with a picture grid to switch
  between them (`NGLVieweR_gallery()`, `NGLVieweR_library()`);
  `save_html_page()` writes self-contained pages.
* Views: an object-aware starting view (`view`, `tilt`, `rotate`, `fill`
  of `NGLVieweR_mole()`), which can also be given as a view basis of one's
  own.
* Surface themes and materials (`surface_theme()`, `ngl_material()`) and
  colour scales (`color_scale()`, `mep_colors()`).

## 2-D plots

Every plot is a 'ggplot2' object, or an interactive 'plotly' widget with
`interactive = TRUE` (default `getOption("Ouroboros.interactive")`):
orbital energy levels and molecular orbital diagrams with fragment
orbitals (`plot_mo_levels()`, `plot_mo_diagram()`), SCF and
geometry-optimisation histories, IR and Raman spectra, UV-Vis spectra,
potential energy scans, method comparisons, energy decompositions,
Jacob's ladder of density functionals, basis-set exponents and radial
functions, band structures, densities of states and equations of state,
protein fluctuations and binding-site interaction energies.

## Frequent tasks with 'PySCF' results (need 'RPySCF')

* Orbitals, densities and potentials as cube files (`orbital_cube()`,
  `density_cube()`, `density_difference()`, `mep_points()`,
  `electric_field()`), molden files (`molden_from_scf()`).
* Tables of orbitals, charges and excitations (`mo_table()`,
  `atomic_charges()`, `esp_charges()`, `excitation_table()`,
  `td_spectrum()`), vibrations with IR intensities and Raman activities
  (`harmonic_analysis()`, `vibrational_intensities()`, `vib_spectrum()`),
  geometry optimisation trajectories (`geomopt_trajectory()`), energy
  decompositions, diatomic constants and complete-basis-set extrapolation
  (`cbs_extrapolate()`).
* Periodic calculations: `pyscf_cell()`, k-point paths and Brillouin zones,
  band structures, densities of states, equation-of-state fits.
* Quantum chemistry on proteins: binding-site fragments with
  counterpoise-corrected interaction energies (`interaction_energies()`),
  protein point charges for QM/MM embedding (`protein_charges()`) and
  excitation densities.

## Import and export

* File formats: SDF (V2000 and V3000), XYZ, PDB, mol2, CIF, cube and
  molden (`read_*()` / `write_*()`, `molden_load()`).
  Cube files of other programs can be drawn directly (`addCube()`), and a
  density and a potential cube give an electrostatic potential surface
  (`addMep(density =, potential =)`).
* PubChem: search, identifiers, properties, synonyms, 3-D conformers
  (`pubchem_molecule()`, `pubchem_search()`, ...).
* Molecules from SMILES and InChI with 'RDKit' (`smiles_molecule()`,
  `inchi_molecule()`), bond orders from geometries (`guess_bond_orders()`).
* Proteins from UniProt, the RCSB Protein Data Bank and the AlphaFold
  Protein Structure Database (`uniprot_search()`, `rcsb_structure()`,
  `alphafold_structure()`), ligands from the Chemical Component Dictionary
  (`rcsb_chem_comp()`).
* Crystal structures from the Crystallography Open Database
  (`cod_search()`, `cod_crystal()`, `read_cif()`).

## Ready-made data

* Two molecule libraries, `molecule_library()`: 40 small molecules and 28
  biomolecules (nucleobases and amino acids), with B3LYP/6-31G* geometries
  (def2-SVP for HI), browsable as galleries.
* Crystal structures from the COD (11 CIF files: molecular, ionic, network
  and metallic crystals, and semiconductors), with cohesive and lattice
  energies of 10 of them from periodic PBE calculations.
* The Chemical Component Dictionary entries of the 20 standard amino acids
  and two protein structures, so that the examples work without a network
  connection.

## Themes

* Small molecules: orbitals, densities, electrostatic potentials,
  vibrations, spectra and hydrogen-bonded complexes such as DNA base pairs.
* Proteins: structures from the databases, elastic network normal modes
  (`anm_modes()`), superposition (`align_structures()`), binding sites cut
  out for quantum chemistry (`binding_site()`), and a ligand in its pocket.
* Crystals: unit cells, supercells and primitive cells, dopants, and
  periodic DFT.

## Vignettes

* "Getting started with Ouroboros".
* Quarto vignettes on Hartree-Fock, electron correlation beyond
  Hartree-Fock, density functional theory, basis sets, crystals with
  periodic boundaries, and proteins. They show the methods of quantum
  chemistry with worked examples and interactive figures. Installed
  packages carry the text and code; the full pages with all results are on
  the package website.

## Demos

* Eight demos, listed by `demo(package = "Ouroboros")`: galleries of
  hydrogen-like s to g orbitals and of hybrid orbitals (no PySCF needed),
  the pi orbitals and all 30 vibrations of benzene with their IR and Raman
  spectra, the orbitals of water, the surface themes, the colour scales of
  the electrostatic potential, the viewer controls, and crystal structures
  from the COD with their cohesive and lattice energies. Each demo writes
  its page to a temporary folder and opens it in the browser.

## Requirements

* R (>= 4.1) and 'NGLVieweR'. 'ggplot2' and 'plotly' for plots.
* [RPySCF](https://github.com/akihav-utu/RPySCF) (>= 0.1.0, with Python and
  'PySCF') for the calculations; optional Python
  packages for some functions: 'RDKit' (SMILES, InChI, bond orders),
  'geomeTRIC' (geometry optimisation), 'spglib' (space groups), 'OpenMM'
  (protein point charges) and 'dftd4' (dispersion corrections).

## Development and use of AI

Ouroboros was co-created with Claude Science, an AI research assistant by
Anthropic. The author set the goals, the choice of topics and examples,
the design and naming rules and the look of the figures, reviewed the
results and guided the debugging. Claude Science wrote the code, the help
pages, the tests and the vignettes, ran the calculations and the package
checks, and checked the results against references.

## Author

Ouroboros is a hobby project of the author, Aki Havulinna. It is not
affiliated with or endorsed by the developers of 'PySCF', 'NGL' or
'NGLVieweR'.
