# Ouroboros: molecular visualisation of quantum chemistry results

Visualises results from 'RPySCF' and other quantum chemistry programs
with 'NGLVieweR' (the R htmlwidget for the NGL viewer): molecular
structures, molecular orbitals, densities and per-atom properties. It
also imports structures from 'PubChem' and exports them in text formats,
builds 3-D structures from SMILES with 'RDKit', and shows protein
structures from the RCSB PDB and AlphaFold DB found through UniProt.

## Details

Main functions:

- Molecules:
  [`molecule()`](https://akihav-utu.github.io/Ouroboros/reference/molecule.md),
  [`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md),
  [`read_sdf()`](https://akihav-utu.github.io/Ouroboros/reference/read_sdf.md),
  [`read_xyz()`](https://akihav-utu.github.io/Ouroboros/reference/read_xyz.md),
  [`read_pdb()`](https://akihav-utu.github.io/Ouroboros/reference/write_pdb.md),
  [`write_sdf()`](https://akihav-utu.github.io/Ouroboros/reference/read_sdf.md),
  [`write_xyz()`](https://akihav-utu.github.io/Ouroboros/reference/read_xyz.md),
  [`write_pdb()`](https://akihav-utu.github.io/Ouroboros/reference/write_pdb.md),
  [`as_atom()`](https://akihav-utu.github.io/Ouroboros/reference/as_atom.md)
  (PySCF `atom` input),
  [`guess_bonds()`](https://akihav-utu.github.io/Ouroboros/reference/guess_bonds.md).

- Viewer:
  [`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md),
  [`addMole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md),
  [`addOrbital()`](https://akihav-utu.github.io/Ouroboros/reference/addOrbital.md),
  [`addDensity()`](https://akihav-utu.github.io/Ouroboros/reference/addOrbital.md),
  [`addMep()`](https://akihav-utu.github.io/Ouroboros/reference/addMep.md),
  [`addCube()`](https://akihav-utu.github.io/Ouroboros/reference/addCube.md),
  [`addAtomValues()`](https://akihav-utu.github.io/Ouroboros/reference/addAtomValues.md),
  [`addTrajectory()`](https://akihav-utu.github.io/Ouroboros/reference/addTrajectory.md),
  [`addNormalMode()`](https://akihav-utu.github.io/Ouroboros/reference/normal_mode_frames.md),
  [`orbitalGadget()`](https://akihav-utu.github.io/Ouroboros/reference/orbitalGadget.md);
  materials and surface themes
  [`ngl_material()`](https://akihav-utu.github.io/Ouroboros/reference/ngl_material.md),
  [`surface_theme()`](https://akihav-utu.github.io/Ouroboros/reference/ngl_material.md);
  mouse and key controls (axis-locked and in-plane rotation, view reset)
  [`setControls()`](https://akihav-utu.github.io/Ouroboros/reference/setControls.md).

- PySCF results (with 'RPySCF'):
  [`orbital_index()`](https://akihav-utu.github.io/Ouroboros/reference/orbital_index.md),
  [`mo_table()`](https://akihav-utu.github.io/Ouroboros/reference/mo_table.md),
  [`atomic_charges()`](https://akihav-utu.github.io/Ouroboros/reference/atomic_charges.md),
  [`spin_populations()`](https://akihav-utu.github.io/Ouroboros/reference/atomic_charges.md),
  [`harmonic_analysis()`](https://akihav-utu.github.io/Ouroboros/reference/harmonic_analysis.md),
  [`geomopt_trajectory()`](https://akihav-utu.github.io/Ouroboros/reference/geomopt_trajectory.md),
  [`scf_history()`](https://akihav-utu.github.io/Ouroboros/reference/scf_history.md),
  [`td_spectrum()`](https://akihav-utu.github.io/Ouroboros/reference/td_spectrum.md),
  [`cubegen_orbital()`](https://akihav-utu.github.io/Ouroboros/reference/cubegen_orbital.md),
  [`molden_from_scf()`](https://akihav-utu.github.io/Ouroboros/reference/molden_from_scf.md),
  [`molden_load()`](https://akihav-utu.github.io/Ouroboros/reference/molden_load.md).

- Cube files:
  [`read_cube()`](https://akihav-utu.github.io/Ouroboros/reference/read_cube.md),
  [`write_cube()`](https://akihav-utu.github.io/Ouroboros/reference/read_cube.md),
  [`orbital_cube()`](https://akihav-utu.github.io/Ouroboros/reference/orbital_cube.md).

- Plots (with 'ggplot2'):
  [`plot_mo_levels()`](https://akihav-utu.github.io/Ouroboros/reference/plot_mo_levels.md),
  [`plot_mo_diagram()`](https://akihav-utu.github.io/Ouroboros/reference/plot_mo_diagram.md),
  [`plot_scf_history()`](https://akihav-utu.github.io/Ouroboros/reference/plot_scf_history.md),
  [`plot_spectrum()`](https://akihav-utu.github.io/Ouroboros/reference/td_spectrum.md).
  Labels use Unicode symbols (Greek letters, the minus sign,
  superscripts), which the screen, png(), 'ragg' and Cairo devices draw
  but the plain pdf() device does not; save PDF files with
  `ggplot2::ggsave(file, device = grDevices::cairo_pdf)`.

- PubChem:
  [`pubchem_cids()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_cids.md),
  [`pubchem_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_cids.md),
  [`pubchem_mole()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_mole.md),
  [`pubchem_sdf()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_cids.md),
  [`pubchem_property()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_cids.md),
  [`pubchem_synonyms()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_synonyms.md),
  [`pubchem_conformers()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_synonyms.md),
  [`pubchem_search()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_synonyms.md);
  from SMILES (with RDKit):
  [`smiles_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/smiles_molecule.md).

- Proteins:
  [`uniprot_search()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md),
  [`uniprot_entry()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md),
  [`uniprot_pdb()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md),
  [`uniprot_structure()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md),
  [`rcsb_structure()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md),
  [`alphafold_structure()`](https://akihav-utu.github.io/Ouroboros/reference/uniprot_search.md),
  [`read_structure()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_structure.md),
  [`NGLVieweR_structure()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_structure.md),
  [`write_structure()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_structure.md),
  [`structure_atoms()`](https://akihav-utu.github.io/Ouroboros/reference/structure_atoms.md);
  elastic network modes
  [`anm_modes()`](https://akihav-utu.github.io/Ouroboros/reference/anm_modes.md)
  (animated with
  [`addNormalMode()`](https://akihav-utu.github.io/Ouroboros/reference/normal_mode_frames.md),
  plotted with
  [`plot_fluctuations()`](https://akihav-utu.github.io/Ouroboros/reference/plot_fluctuations.md));
  superposition
  [`align_structures()`](https://akihav-utu.github.io/Ouroboros/reference/align_structures.md),
  [`addStructure()`](https://akihav-utu.github.io/Ouroboros/reference/addStructure.md);
  binding sites for quantum chemistry
  [`binding_site()`](https://akihav-utu.github.io/Ouroboros/reference/binding_site.md),
  [`addBindingSite()`](https://akihav-utu.github.io/Ouroboros/reference/addBindingSite.md),
  with chemistry from
  [`rcsb_chem_comp()`](https://akihav-utu.github.io/Ouroboros/reference/rcsb_chem_comp.md);
  quantum chemistry on sites
  [`site_fragments()`](https://akihav-utu.github.io/Ouroboros/reference/site_fragments.md),
  [`interaction_energies()`](https://akihav-utu.github.io/Ouroboros/reference/interaction_energies.md),
  [`plot_interactions()`](https://akihav-utu.github.io/Ouroboros/reference/plot_interactions.md);
  protein point charges for QM/MM
  [`protein_charges()`](https://akihav-utu.github.io/Ouroboros/reference/protein_charges.md),
  [`addPointCharges()`](https://akihav-utu.github.io/Ouroboros/reference/addPointCharges.md);
  excited states
  [`excitation_density()`](https://akihav-utu.github.io/Ouroboros/reference/excitation_density.md),
  [`addExcitationDensity()`](https://akihav-utu.github.io/Ouroboros/reference/excitation_density.md).

Orbital and atom numbers are R column and row numbers (1-based), unlike
PySCF's 0-based indices.

Citing: see `citation("Ouroboros")`. Results computed with PySCF should
also cite PySCF (`citation("RPySCF")`).

## References

A. S. Rose, A. R. Bradley, Y. Valasatava, J. M. Duarte, A. Prlic and P.
W. Rose, NGL viewer: web-based molecular graphics for large complexes,
Bioinformatics 34, 3755 (2018).
[doi:10.1093/bioinformatics/bty419](https://doi.org/10.1093/bioinformatics/bty419)

A. S. Rose and P. W. Hildebrand, NGL Viewer: a web application for
molecular visualization, Nucleic Acids Res. 43, W576 (2015).
[doi:10.1093/nar/gkv402](https://doi.org/10.1093/nar/gkv402)

S. Kim, J. Chen, T. Cheng, A. Gindulyte, J. He, S. He, Q. Li, B. A.
Shoemaker, P. A. Thiessen, B. Yu, L. Zaslavsky, J. Zhang and E. E.
Bolton, PubChem 2025 update, Nucleic Acids Res. 53, D1516 (2025).
[doi:10.1093/nar/gkae1059](https://doi.org/10.1093/nar/gkae1059)

S. Kim, P. A. Thiessen, E. E. Bolton and S. H. Bryant, PUG-SOAP and
PUG-REST: web services for programmatic access to chemical information
in PubChem, Nucleic Acids Res. 43, W605 (2015).
[doi:10.1093/nar/gkv396](https://doi.org/10.1093/nar/gkv396)

## Author

**Maintainer and author**: Aki Havulinna <aki.havulinna@utu.fi>

Use of AI: This package was co-created with Claude Science.
