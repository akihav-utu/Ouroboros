#' Ouroboros: molecular visualisation of quantum chemistry results
#'
#' Visualises results from 'RPySCF' and other quantum chemistry programs
#' with 'NGLVieweR' (the R htmlwidget for the NGL viewer): molecular
#' structures, molecular orbitals, densities and per-atom properties. It also
#' imports structures from 'PubChem' and exports them in text formats, builds
#' 3-D structures from SMILES with 'RDKit', and shows protein structures from
#' the RCSB PDB and AlphaFold DB found through UniProt.
#'
#' Main functions:
#'
#' * Molecules: [molecule()], [as_molecule()], [read_sdf()], [read_xyz()],
#'   [read_pdb()], [write_sdf()], [write_xyz()], [write_pdb()], [as_atom()]
#'   (PySCF `atom` input), [guess_bonds()].
#' * Viewer: [NGLVieweR_mole()], [addMole()], [addOrbital()], [addDensity()],
#'   [addMep()], [addCube()], [addAtomValues()], [addTrajectory()],
#'   [addNormalMode()], [orbitalGadget()]; materials and surface themes
#'   [ngl_material()], [surface_theme()]; mouse and key controls (axis-locked
#'   and in-plane rotation, view reset) [setControls()].
#' * PySCF results (with 'RPySCF'): [orbital_index()], [mo_table()],
#'   [atomic_charges()], [spin_populations()], [harmonic_analysis()],
#'   [geomopt_trajectory()], [scf_history()], [td_spectrum()],
#'   [cubegen_orbital()], [molden_from_scf()], [molden_load()].
#' * Cube files: [read_cube()], [write_cube()], [orbital_cube()].
#' * Plots (with 'ggplot2'): [plot_mo_levels()], [plot_mo_diagram()], [plot_scf_history()],
#'   [plot_spectrum()]. Labels use Unicode symbols (Greek letters, the minus
#'   sign, superscripts), which the screen, png(), 'ragg' and Cairo devices
#'   draw but the plain pdf() device does not; save PDF files with
#'   `ggplot2::ggsave(file, device = grDevices::cairo_pdf)`.
#' * PubChem: [pubchem_cids()], [pubchem_molecule()], [pubchem_mole()],
#'   [pubchem_sdf()], [pubchem_property()], [pubchem_synonyms()],
#'   [pubchem_conformers()], [pubchem_search()]; from SMILES (with RDKit):
#'   [smiles_molecule()].
#' * Proteins: [uniprot_search()], [uniprot_entry()], [uniprot_pdb()],
#'   [uniprot_structure()], [rcsb_structure()], [alphafold_structure()],
#'   [read_structure()], [NGLVieweR_structure()], [write_structure()],
#'   [structure_atoms()]; elastic network modes [anm_modes()] (animated with
#'   [addNormalMode()], plotted with [plot_fluctuations()]); superposition
#'   [align_structures()], [addStructure()]; binding sites for quantum
#'   chemistry [binding_site()], [addBindingSite()], with chemistry from
#'   [rcsb_chem_comp()]; quantum chemistry on sites [site_fragments()],
#'   [interaction_energies()], [plot_interactions()]; protein point charges
#'   for QM/MM [protein_charges()], [addPointCharges()]; excited states
#'   [excitation_density()], [addExcitationDensity()].
#'
#' Orbital and atom numbers are R column and row numbers (1-based), unlike
#' PySCF's 0-based indices.
#'
#' Citing: see `citation("Ouroboros")`. Results computed with PySCF should
#' also cite PySCF (`citation("RPySCF")`).
#'
#' @references
#' A. S. Rose, A. R. Bradley, Y. Valasatava, J. M. Duarte, A. Prlic and
#' P. W. Rose, NGL viewer: web-based molecular graphics for large complexes,
#' Bioinformatics 34, 3755 (2018). \doi{10.1093/bioinformatics/bty419}
#'
#' A. S. Rose and P. W. Hildebrand, NGL Viewer: a web application for
#' molecular visualization, Nucleic Acids Res. 43, W576 (2015).
#' \doi{10.1093/nar/gkv402}
#'
#' S. Kim, J. Chen, T. Cheng, A. Gindulyte, J. He, S. He, Q. Li,
#' B. A. Shoemaker, P. A. Thiessen, B. Yu, L. Zaslavsky, J. Zhang and
#' E. E. Bolton, PubChem 2025 update, Nucleic Acids Res. 53, D1516 (2025).
#' \doi{10.1093/nar/gkae1059}
#'
#' S. Kim, P. A. Thiessen, E. E. Bolton and S. H. Bryant, PUG-SOAP and
#' PUG-REST: web services for programmatic access to chemical information in
#' PubChem, Nucleic Acids Res. 43, W605 (2015). \doi{10.1093/nar/gkv396}
#'
#' @author
#' **Maintainer and author**: Aki Havulinna \email{aki.havulinna@utu.fi}
#'
#' Use of AI: This package was co-created with Claude Science.
#'
#' @importFrom NGLVieweR NGLVieweR
#' @keywords internal
"_PACKAGE"

utils::globalVariables(".data")
