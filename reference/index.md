# Package index

## Molecules

The molecule object, conversions and file formats.

- [`molecule()`](https://akihav-utu.github.io/Ouroboros/reference/molecule.md)
  : Molecules

- [`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
  : Convert objects to molecules

- [`as_molecule(`*`<pyscf.gto.mole.Mole>`*`)`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule_pyscf.md)
  [`as_molecule(`*`<python.builtin.object>`*`)`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule_pyscf.md)
  : Molecules from PySCF objects

- [`guess_bonds()`](https://akihav-utu.github.io/Ouroboros/reference/guess_bonds.md)
  : Guess bonds from interatomic distances

- [`as_atom()`](https://akihav-utu.github.io/Ouroboros/reference/as_atom.md)
  :

  PySCF `atom` input from a molecule

- [`read_sdf()`](https://akihav-utu.github.io/Ouroboros/reference/read_sdf.md)
  [`write_sdf()`](https://akihav-utu.github.io/Ouroboros/reference/read_sdf.md)
  : Read and write SDF/MOL files

- [`read_xyz()`](https://akihav-utu.github.io/Ouroboros/reference/read_xyz.md)
  [`write_xyz()`](https://akihav-utu.github.io/Ouroboros/reference/read_xyz.md)
  : Read and write XYZ files

- [`write_pdb()`](https://akihav-utu.github.io/Ouroboros/reference/write_pdb.md)
  [`read_pdb()`](https://akihav-utu.github.io/Ouroboros/reference/write_pdb.md)
  : Read and write PDB files

- [`read_cube()`](https://akihav-utu.github.io/Ouroboros/reference/read_cube.md)
  [`write_cube()`](https://akihav-utu.github.io/Ouroboros/reference/read_cube.md)
  : Read and write Gaussian cube files

- [`smiles_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/smiles_molecule.md)
  : Molecules from SMILES with RDKit

- [`read_mol2()`](https://akihav-utu.github.io/Ouroboros/reference/read_mol2.md)
  [`write_mol2()`](https://akihav-utu.github.io/Ouroboros/reference/read_mol2.md)
  : Read and write MOL2 files

- [`inchi_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/inchi_molecule.md)
  [`molecule_inchi()`](https://akihav-utu.github.io/Ouroboros/reference/inchi_molecule.md)
  [`molecule_smiles()`](https://akihav-utu.github.io/Ouroboros/reference/inchi_molecule.md)
  : Molecules from InChI, and InChI or SMILES from molecules

- [`internal_coordinates()`](https://akihav-utu.github.io/Ouroboros/reference/internal_coordinates.md)
  : Bond lengths, angles and dihedral angles

## Molecule library

The bundled molecule libraries and their galleries.

- [`molecule_library()`](https://akihav-utu.github.io/Ouroboros/reference/molecule_library.md)
  [`library_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/molecule_library.md)
  [`library_mole()`](https://akihav-utu.github.io/Ouroboros/reference/molecule_library.md)
  [`write_molecule_library()`](https://akihav-utu.github.io/Ouroboros/reference/molecule_library.md)
  [`as.data.frame(`*`<ouroboros_library>`*`)`](https://akihav-utu.github.io/Ouroboros/reference/molecule_library.md)
  : Molecule libraries
- [`NGLVieweR_library()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_library.md)
  : A gallery of a molecule library

## Viewer

NGLVieweR widgets and the functions that add to them.

- [`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md)
  [`addMole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md)
  : NGLVieweR widgets for molecules
- [`addCube()`](https://akihav-utu.github.io/Ouroboros/reference/addCube.md)
  : Add a cube volume as isosurfaces
- [`addOrbital()`](https://akihav-utu.github.io/Ouroboros/reference/addOrbital.md)
  [`addDensity()`](https://akihav-utu.github.io/Ouroboros/reference/addOrbital.md)
  : Add a molecular orbital or a density
- [`addMep()`](https://akihav-utu.github.io/Ouroboros/reference/addMep.md)
  : Add the electrostatic potential on a density surface
- [`mep_domain()`](https://akihav-utu.github.io/Ouroboros/reference/mep_domain.md)
  : Colour domain for a potential on a density surface
- [`addAtomValues()`](https://akihav-utu.github.io/Ouroboros/reference/addAtomValues.md)
  : Colour atoms by values
- [`ngl_material()`](https://akihav-utu.github.io/Ouroboros/reference/ngl_material.md)
  [`ngl_materials()`](https://akihav-utu.github.io/Ouroboros/reference/ngl_material.md)
  [`surface_theme()`](https://akihav-utu.github.io/Ouroboros/reference/ngl_material.md)
  [`surface_themes()`](https://akihav-utu.github.io/Ouroboros/reference/ngl_material.md)
  : Materials and surface themes
- [`setControls()`](https://akihav-utu.github.io/Ouroboros/reference/setControls.md)
  : Mouse and key controls of the viewers
- [`addVisibilityToggle()`](https://akihav-utu.github.io/Ouroboros/reference/addVisibilityToggle.md)
  : Add a button that shows or hides components
- [`addShape()`](https://akihav-utu.github.io/Ouroboros/reference/addShape.md)
  : Add shapes: cylinders, arrows, spheres and text
- [`addTrajectory()`](https://akihav-utu.github.io/Ouroboros/reference/addTrajectory.md)
  : Add a trajectory
- [`normal_mode_frames()`](https://akihav-utu.github.io/Ouroboros/reference/normal_mode_frames.md)
  [`addNormalMode()`](https://akihav-utu.github.io/Ouroboros/reference/normal_mode_frames.md)
  : Normal mode animations
- [`orbitalGadget()`](https://akihav-utu.github.io/Ouroboros/reference/orbitalGadget.md)
  : Interactive orbital viewer
- [`save_html_page()`](https://akihav-utu.github.io/Ouroboros/reference/save_html_page.md)
  : Save a viewer or a page of viewers as one HTML file
- [`NGLVieweR_gallery()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_gallery.md)
  : Several viewers as one gallery
- [`normal_mode_gallery()`](https://akihav-utu.github.io/Ouroboros/reference/normal_mode_gallery.md)
  : Gallery of normal modes
- [`addDipole()`](https://akihav-utu.github.io/Ouroboros/reference/addDipole.md)
  : Add a dipole-moment arrow
- [`addStyleToggle()`](https://akihav-utu.github.io/Ouroboros/reference/addStyleToggle.md)
  : A button that switches between drawing styles
- [`addBondOrderToggle()`](https://akihav-utu.github.io/Ouroboros/reference/addBondOrderToggle.md)
  : A button that shows or hides multiple bonds
- [`addSignToggle()`](https://akihav-utu.github.io/Ouroboros/reference/addSignToggle.md)
  : Add a button that swaps the colours of the two signs
- [`addColorScaleToggle()`](https://akihav-utu.github.io/Ouroboros/reference/addColorScaleToggle.md)
  : Add a button that switches the colour scale of potential surfaces
- [`color_scale()`](https://akihav-utu.github.io/Ouroboros/reference/color_scale.md)
  [`color_scales()`](https://akihav-utu.github.io/Ouroboros/reference/color_scale.md)
  : Colour scales for potentials and densities
- [`mep_colors()`](https://akihav-utu.github.io/Ouroboros/reference/mep_colors.md)
  : Vivid colour scales for a potential on a density surface

## PySCF results

Need ‘RPySCF’.

- [`orbital_index()`](https://akihav-utu.github.io/Ouroboros/reference/orbital_index.md)
  : Orbital numbers from names
- [`orbital_cube()`](https://akihav-utu.github.io/Ouroboros/reference/orbital_cube.md)
  : Orbital cube
- [`mo_table()`](https://akihav-utu.github.io/Ouroboros/reference/mo_table.md)
  : Orbital energies and occupations
- [`atomic_charges()`](https://akihav-utu.github.io/Ouroboros/reference/atomic_charges.md)
  [`spin_populations()`](https://akihav-utu.github.io/Ouroboros/reference/atomic_charges.md)
  : Atomic charges and spin populations
- [`harmonic_analysis()`](https://akihav-utu.github.io/Ouroboros/reference/harmonic_analysis.md)
  : Harmonic vibrational analysis
- [`geomopt_trajectory()`](https://akihav-utu.github.io/Ouroboros/reference/geomopt_trajectory.md)
  : Geometry optimisation with a trajectory
- [`scf_history()`](https://akihav-utu.github.io/Ouroboros/reference/scf_history.md)
  : SCF iterations
- [`td_spectrum()`](https://akihav-utu.github.io/Ouroboros/reference/td_spectrum.md)
  [`plot_spectrum()`](https://akihav-utu.github.io/Ouroboros/reference/td_spectrum.md)
  : Electronic absorption spectrum from TDDFT/TDA
- [`cubegen_orbital()`](https://akihav-utu.github.io/Ouroboros/reference/cubegen_orbital.md)
  [`cubegen_density()`](https://akihav-utu.github.io/Ouroboros/reference/cubegen_orbital.md)
  [`cubegen_mep()`](https://akihav-utu.github.io/Ouroboros/reference/cubegen_orbital.md)
  : Cube files with PySCF's cubegen
- [`molden_from_scf()`](https://akihav-utu.github.io/Ouroboros/reference/molden_from_scf.md)
  [`molden_from_mo()`](https://akihav-utu.github.io/Ouroboros/reference/molden_from_scf.md)
  : Molden files with PySCF
- [`molden_load()`](https://akihav-utu.github.io/Ouroboros/reference/molden_load.md)
  : Load a molden file with PySCF
- [`excitation_table()`](https://akihav-utu.github.io/Ouroboros/reference/excitation_table.md)
  : Table of excited states
- [`energy_decomposition()`](https://akihav-utu.github.io/Ouroboros/reference/energy_decomposition.md)
  : Energy terms of HF and Kohn-Sham results
- [`esp_charges()`](https://akihav-utu.github.io/Ouroboros/reference/esp_charges.md)
  : Atomic charges fitted to the electrostatic potential
- [`vibrational_intensities()`](https://akihav-utu.github.io/Ouroboros/reference/vibrational_intensities.md)
  : Infrared intensities and Raman activities of normal modes
- [`vib_spectrum()`](https://akihav-utu.github.io/Ouroboros/reference/vib_spectrum.md)
  [`plot_vib_spectrum()`](https://akihav-utu.github.io/Ouroboros/reference/vib_spectrum.md)
  : Broadened infrared and Raman spectra
- [`diatomic_constants()`](https://akihav-utu.github.io/Ouroboros/reference/diatomic_constants.md)
  : Spectroscopic constants of a diatomic potential energy curve
- [`cbs_extrapolate()`](https://akihav-utu.github.io/Ouroboros/reference/cbs_extrapolate.md)
  : Complete-basis-set extrapolation

## Plots

Need ‘ggplot2’.

- [`plot_mo_levels()`](https://akihav-utu.github.io/Ouroboros/reference/plot_mo_levels.md)
  : Orbital energy level diagram
- [`plot_scf_history()`](https://akihav-utu.github.io/Ouroboros/reference/plot_scf_history.md)
  : SCF convergence plot
- [`plot_mo_diagram()`](https://akihav-utu.github.io/Ouroboros/reference/plot_mo_diagram.md)
  : Molecular orbital correlation diagram
- [`plot_geomopt_history()`](https://akihav-utu.github.io/Ouroboros/reference/plot_geomopt_history.md)
  : Geometry optimisation history
- [`plot_method_comparison()`](https://akihav-utu.github.io/Ouroboros/reference/plot_method_comparison.md)
  : Compare a property across methods
- [`plot_scan()`](https://akihav-utu.github.io/Ouroboros/reference/plot_scan.md)
  : Potential energy curves of several methods
- [`plot_energy_decomposition()`](https://akihav-utu.github.io/Ouroboros/reference/plot_energy_decomposition.md)
  : Plot the energy terms of several methods
- [`plot_jacobs_ladder()`](https://akihav-utu.github.io/Ouroboros/reference/plot_jacobs_ladder.md)
  : Jacob's ladder of density functionals

## Basis sets

Basis-set tables, Slater and Gaussian functions; some need ‘RPySCF’.

- [`basis_table()`](https://akihav-utu.github.io/Ouroboros/reference/basis_table.md)
  : Basis set as a table
- [`basis_summary()`](https://akihav-utu.github.io/Ouroboros/reference/basis_summary.md)
  : Composition of a basis set
- [`basis_function_cube()`](https://akihav-utu.github.io/Ouroboros/reference/basis_function_cube.md)
  [`addBasisFunction()`](https://akihav-utu.github.io/Ouroboros/reference/basis_function_cube.md)
  : A single basis function on a grid
- [`plot_basis_exponents()`](https://akihav-utu.github.io/Ouroboros/reference/plot_basis_exponents.md)
  : Plot the exponents of a basis set
- [`sto_function()`](https://akihav-utu.github.io/Ouroboros/reference/sto_function.md)
  [`gto_function()`](https://akihav-utu.github.io/Ouroboros/reference/sto_function.md)
  : Slater and Gaussian radial functions
- [`sto_fit()`](https://akihav-utu.github.io/Ouroboros/reference/sto_fit.md)
  : Least-squares fit of a Slater function by Gaussians (STO-nG)
- [`radial_values()`](https://akihav-utu.github.io/Ouroboros/reference/radial_values.md)
  : Values of a radial function
- [`plot_radial_functions()`](https://akihav-utu.github.io/Ouroboros/reference/plot_radial_functions.md)
  : Plot radial functions

## PubChem

- [`pubchem_cids()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_cids.md)
  [`pubchem_sdf()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_cids.md)
  [`pubchem_property()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_cids.md)
  [`pubchem_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_cids.md)
  : PubChem compounds
- [`pubchem_mole()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_mole.md)
  : A PySCF molecule from PubChem
- [`pubchem_synonyms()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_synonyms.md)
  [`pubchem_conformers()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_synonyms.md)
  [`pubchem_conformer_sdf()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_synonyms.md)
  [`pubchem_search()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_synonyms.md)
  : More PubChem requests

## Crystals

Small-molecule crystal structures from CIF files and the COD; cells,
supercells and dopants.

- [`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md)
  [`cod_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md)
  [`cod_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md)
  [`cod_search()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md)
  : Crystal structures from CIF files and the Crystallography Open
  Database
- [`NGLVieweR_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_crystal.md)
  : NGLVieweR widget for crystal structures
- [`guess_bond_orders()`](https://akihav-utu.github.io/Ouroboros/reference/guess_bond_orders.md)
  : Bond orders from coordinates
- [`primitive_cell()`](https://akihav-utu.github.io/Ouroboros/reference/primitive_cell.md)
  : Primitive cell of a centred crystal
- [`supercell()`](https://akihav-utu.github.io/Ouroboros/reference/supercell.md)
  : Supercell of a crystal
- [`scale_cell()`](https://akihav-utu.github.io/Ouroboros/reference/scale_cell.md)
  : Scale a crystal uniformly
- [`dope_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/dope_crystal.md)
  : Substitutional dopants in a crystal

## Periodic calculations

Periodic DFT with PySCF: cells, k-points, bands, densities of states,
equations of state; need ‘RPySCF’.

- [`pyscf_cell()`](https://akihav-utu.github.io/Ouroboros/reference/pyscf_cell.md)
  [`as_molecule(`*`<pyscf.pbc.gto.cell.Cell>`*`)`](https://akihav-utu.github.io/Ouroboros/reference/pyscf_cell.md)
  : PySCF periodic cells from crystals
- [`kpath()`](https://akihav-utu.github.io/Ouroboros/reference/kpath.md)
  : k-point paths through the Brillouin zone
- [`special_kpoints()`](https://akihav-utu.github.io/Ouroboros/reference/special_kpoints.md)
  : Special points of the Brillouin zone
- [`brillouin_zone()`](https://akihav-utu.github.io/Ouroboros/reference/brillouin_zone.md)
  : The first Brillouin zone of a crystal
- [`NGLVieweR_brillouin_zone()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_brillouin_zone.md)
  : View the Brillouin zone with a k-point path
- [`band_structure()`](https://akihav-utu.github.io/Ouroboros/reference/band_structure.md)
  : Band structure of a periodic calculation
- [`density_of_states()`](https://akihav-utu.github.io/Ouroboros/reference/density_of_states.md)
  : Density of states of a periodic calculation
- [`plot_band_structure()`](https://akihav-utu.github.io/Ouroboros/reference/plot_band_structure.md)
  : Plot a band structure (with the density of states)
- [`plot_dos()`](https://akihav-utu.github.io/Ouroboros/reference/plot_dos.md)
  : Plot a density of states
- [`eos_fit()`](https://akihav-utu.github.io/Ouroboros/reference/eos_fit.md)
  : Equation of state: equilibrium volume and bulk modulus
- [`plot_eos()`](https://akihav-utu.github.io/Ouroboros/reference/plot_eos.md)
  : Plot an equation of state
- [`cell_density_cube()`](https://akihav-utu.github.io/Ouroboros/reference/cell_density_cube.md)
  : Electron density of a periodic calculation as a cube

## Proteins

UniProt, RCSB PDB and AlphaFold DB; dynamics, comparison and binding
sites.

- [`uniprot_search()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md)
  [`uniprot_entry()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md)
  [`uniprot_pdb()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md)
  [`rcsb_structure()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md)
  [`alphafold_structure()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md)
  [`uniprot_structure()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md)
  : Protein structures from UniProt, the PDB and AlphaFold DB
- [`NGLVieweR_structure()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_structure.md)
  [`read_structure()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_structure.md)
  [`write_structure()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_structure.md)
  : Show and save protein structures
- [`structure_atoms()`](https://akihav-utu.github.io/Ouroboros/reference/structure_atoms.md)
  : Atoms of a protein structure
- [`anm_modes()`](https://akihav-utu.github.io/Ouroboros/reference/anm_modes.md)
  : Elastic network normal modes of a protein
- [`plot_fluctuations()`](https://akihav-utu.github.io/Ouroboros/reference/plot_fluctuations.md)
  : Plot Calpha fluctuations
- [`align_structures()`](https://akihav-utu.github.io/Ouroboros/reference/align_structures.md)
  : Superpose two protein structures
- [`addStructure()`](https://akihav-utu.github.io/Ouroboros/reference/addStructure.md)
  : Add a structure to a widget
- [`transform_structure()`](https://akihav-utu.github.io/Ouroboros/reference/transform_structure.md)
  : Rotate and translate a structure
- [`binding_site()`](https://akihav-utu.github.io/Ouroboros/reference/binding_site.md)
  : Extract a binding site for quantum chemistry
- [`addBindingSite()`](https://akihav-utu.github.io/Ouroboros/reference/addBindingSite.md)
  : Show a binding site in a protein
- [`rcsb_chem_comp()`](https://akihav-utu.github.io/Ouroboros/reference/rcsb_chem_comp.md)
  : Chemical components from the RCSB PDB

## Quantum chemistry on proteins

Binding-site interaction energies and QM/MM embedding; need ‘RPySCF’.

- [`site_fragments()`](https://akihav-utu.github.io/Ouroboros/reference/site_fragments.md)
  : Fragments of a binding site
- [`interaction_energies()`](https://akihav-utu.github.io/Ouroboros/reference/interaction_energies.md)
  : Ligand-residue interaction energies
- [`plot_interactions()`](https://akihav-utu.github.io/Ouroboros/reference/plot_interactions.md)
  : Plot interaction energies
- [`protein_charges()`](https://akihav-utu.github.io/Ouroboros/reference/protein_charges.md)
  : Point charges of a protein
- [`addPointCharges()`](https://akihav-utu.github.io/Ouroboros/reference/addPointCharges.md)
  : Show point charges
- [`excitation_density()`](https://akihav-utu.github.io/Ouroboros/reference/excitation_density.md)
  [`addExcitationDensity()`](https://akihav-utu.github.io/Ouroboros/reference/excitation_density.md)
  : Excitation densities

## Hydrogen bonds, densities and fields

Complexes such as base pairs; the QM functions need ‘RPySCF’.

- [`hydrogen_bonds()`](https://akihav-utu.github.io/Ouroboros/reference/hydrogen_bonds.md)
  : Hydrogen bonds of a molecule
- [`addHydrogenBonds()`](https://akihav-utu.github.io/Ouroboros/reference/addHydrogenBonds.md)
  : Add hydrogen bonds as dashed lines
- [`molecule_fragments()`](https://akihav-utu.github.io/Ouroboros/reference/molecule_fragments.md)
  : Fragments of a molecule
- [`align_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/align_molecule.md)
  : Superpose a molecule on a reference by matching atoms
- [`density_cube()`](https://akihav-utu.github.io/Ouroboros/reference/density_cube.md)
  [`mep_cube()`](https://akihav-utu.github.io/Ouroboros/reference/density_cube.md)
  : Density and potential cubes
- [`density_difference()`](https://akihav-utu.github.io/Ouroboros/reference/density_difference.md)
  [`addDensityDifference()`](https://akihav-utu.github.io/Ouroboros/reference/density_difference.md)
  : Density difference of a complex and its parts
- [`mep_points()`](https://akihav-utu.github.io/Ouroboros/reference/mep_points.md)
  : Electrostatic potential at points
- [`electric_field()`](https://akihav-utu.github.io/Ouroboros/reference/electric_field.md)
  : Electric field at points
- [`plane_points()`](https://akihav-utu.github.io/Ouroboros/reference/plane_points.md)
  : Points on the plane of a molecule
- [`mep_plane()`](https://akihav-utu.github.io/Ouroboros/reference/mep_plane.md)
  : Potential on the plane of a molecule
- [`addContours()`](https://akihav-utu.github.io/Ouroboros/reference/addContours.md)
  : Add contour lines of a plane map
- [`field_lines()`](https://akihav-utu.github.io/Ouroboros/reference/field_lines.md)
  [`addFieldLines()`](https://akihav-utu.github.io/Ouroboros/reference/field_lines.md)
  : Field lines in a plane
- [`addFieldArrows()`](https://akihav-utu.github.io/Ouroboros/reference/addFieldArrows.md)
  : Add electric-field arrows
- [`density_points()`](https://akihav-utu.github.io/Ouroboros/reference/density_points.md)
  : Electron density at points, or on an integration grid

## Package

- [`Ouroboros`](https://akihav-utu.github.io/Ouroboros/reference/Ouroboros-package.md)
  [`Ouroboros-package`](https://akihav-utu.github.io/Ouroboros/reference/Ouroboros-package.md)
  : Ouroboros: molecular visualisation of quantum chemistry results
