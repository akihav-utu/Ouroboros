#' Molecules from SMILES with RDKit
#'
#' Builds a 3-D structure from a SMILES string with RDKit (via 'reticulate'):
#' hydrogens are added (`AddHs`), coordinates are embedded with ETKDG
#' (`EmbedMolecule`, seeded so results are reproducible) and cleaned up with
#' the MMFF94 force field (`MMFFOptimizeMolecule`), or UFF when MMFF has no
#' parameters for the molecule.
#'
#' Use it when the tautomer, charge state or E/Z isomer matters: PubChem
#' standardises tautomers, so [pubchem_molecule()] can return a different
#' tautomer than the one wanted (e.g. isoindigo). The SMILES fixes the
#' structure, e.g. `"O=C1Nc2ccccc2/C1=C1\\C(=O)Nc2ccccc21"` for
#' (E)-isoindigo. A force-field geometry is a starting point; optimise it
#' with PySCF ([geomopt_trajectory()]) before computing properties.
#'
#' Needs the Python package `rdkit` in the Python used by reticulate:
#' `reticulate::py_require("rdkit")` with reticulate's managed environment,
#' otherwise `pip install rdkit` (or `conda install -c conda-forge rdkit`) in
#' your own Python, then restart R.
#'
#' @param smiles A SMILES string.
#' @param seed Random seed of the embedding.
#' @param forcefield `"MMFF"`, `"UFF"` or `"none"` (embedded coordinates
#'   only).
#' @param max_iters Maximum force-field iterations.
#' @param title Title of the molecule; defaults to the SMILES.
#' @return An `ouroboros_molecule` with bond orders and formal charges from
#'   RDKit; the attribute `properties` holds `smiles`, `inchi`, `inchikey`,
#'   `forcefield` and the CIP labels of stereo double bonds and centres
#'   (`cip`).
#' @seealso [inchi_molecule()], [molecule_inchi()], [pubchem_molecule()], [as_atom()].
#' @examples
#' \dontrun{
#' iso <- smiles_molecule("O=C1Nc2ccccc2/C1=C1\\C(=O)Nc2ccccc21",
#'                        title = "(E)-isoindigo")
#' attr(iso, "properties")$cip     # "E"
#' NGLVieweR_mole(iso)
#' }
#' @export
smiles_molecule <- function(smiles, seed = 42, forcefield = c("MMFF", "UFF", "none"),
                            max_iters = 2000, title = smiles) {
  forcefield <- match.arg(forcefield)
  .need_rdkit("smiles_molecule()")
  Chem <- reticulate::import("rdkit.Chem", convert = TRUE)
  m <- Chem$MolFromSmiles(smiles)
  if (is.null(m)) stop("smiles_molecule: RDKit could not parse the SMILES \"", smiles, "\".",
                       call. = FALSE)
  .rdkit_3d(m, seed, forcefield, max_iters, title, "smiles_molecule", smiles,
            list(smiles = smiles))
}

#' Molecules from InChI, and InChI or SMILES from molecules
#'
#' `inchi_molecule()` builds a 3-D structure from an InChI with RDKit, in the
#' same way as [smiles_molecule()] (hydrogens, ETKDG embedding with a fixed
#' seed, MMFF94 or UFF clean-up). The InChI fixes the connectivity, charges
#' and stereochemistry; note that standard InChI (`InChI=1S/`) normalises
#' mobile hydrogens, so the tautomer RDKit builds is one of the equivalent
#' ones (give a SMILES when the tautomer matters).
#'
#' `molecule_inchi()` and `molecule_smiles()` go the other way: anything
#' [as_molecule()] accepts (SDF, MOL2, XYZ, PDB, a PySCF `Mole`, ...) is
#' handed to RDKit and the standard InChI, InChIKey or canonical SMILES is
#' returned. Molecules with a bond table (SDF, MOL2, PubChem, SMILES) are
#' passed as a MOL block, so their bond orders and formal charges are used;
#' molecules without bonds (XYZ, PySCF) get bonds and bond orders from RDKit's
#' `DetermineBonds()` (connectivity from distances, then bond orders, as in
#' xyz2mol),
#' which needs the total `charge` for ions. Stereochemistry is taken from the
#' 3-D coordinates.
#'
#' The InChI is useful as a database key: [pubchem_molecule()] accepts it
#' with `namespace = "inchi"`, and the InChIKey with `namespace = "inchikey"`.
#'
#' Needs the Python package `rdkit` (see [smiles_molecule()]).
#'
#' @param inchi An InChI string (`"InChI=1S/..."`).
#' @inheritParams smiles_molecule
#' @param x A molecule or anything [as_molecule()] accepts.
#' @param key `TRUE` to return the InChIKey instead of the InChI.
#' @param charge Total charge, used only for molecules without bonds;
#'   defaults to the sum of the formal charges (give e.g. `mol$charge` for a
#'   PySCF `Mole`).
#' @param isomeric For `molecule_smiles()`: include stereochemistry.
#' @return `inchi_molecule()`: an `ouroboros_molecule` whose `properties`
#'   hold `inchi`, `inchikey`, `smiles`, `forcefield` and `cip`.
#'   `molecule_inchi()`, `molecule_smiles()`: a string.
#' @seealso [smiles_molecule()], [pubchem_molecule()], [read_mol2()].
#' @examples
#' \dontrun{
#' ala <- inchi_molecule("InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1",
#'                       title = "L-alanine")
#' attr(ala, "properties")$cip      # "S"
#' molecule_inchi(ala, key = TRUE)  # QNAYBMKLOCPYGJ-REOHCLBHSA-N
#' molecule_smiles(ala)
#' # from an XYZ file (no bonds)
#' molecule_inchi(write_xyz(ala))
#' }
#' @export
inchi_molecule <- function(inchi, seed = 42, forcefield = c("MMFF", "UFF", "none"),
                           max_iters = 2000, title = inchi) {
  forcefield <- match.arg(forcefield)
  .need_rdkit("inchi_molecule()")
  Chem <- reticulate::import("rdkit.Chem", convert = TRUE)
  inchi <- trimws(inchi)
  m <- suppressWarnings(Chem$MolFromInchi(inchi))
  if (is.null(m)) stop("inchi_molecule: RDKit could not parse the InChI \"", inchi, "\".",
                       call. = FALSE)
  .rdkit_3d(m, seed, forcefield, max_iters, title, "inchi_molecule", inchi,
            list(smiles = Chem$MolToSmiles(m)))
}

#' @rdname inchi_molecule
#' @export
molecule_inchi <- function(x, key = FALSE, charge = NULL) {
  .need_rdkit("molecule_inchi()")
  Chem <- reticulate::import("rdkit.Chem", convert = TRUE)
  m <- .rdkit_mol(x, charge, "molecule_inchi")
  out <- .rdkit_quiet(if (isTRUE(key)) Chem$MolToInchiKey(m) else Chem$MolToInchi(m))
  if (!nzchar(out)) stop("molecule_inchi: RDKit gave no InChI.", call. = FALSE)
  out
}

#' @rdname inchi_molecule
#' @export
molecule_smiles <- function(x, isomeric = TRUE, charge = NULL) {
  .need_rdkit("molecule_smiles()")
  Chem <- reticulate::import("rdkit.Chem", convert = TRUE)
  m <- Chem$RemoveHs(.rdkit_mol(x, charge, "molecule_smiles"))
  Chem$MolToSmiles(m, isomericSmiles = isTRUE(isomeric))
}

# RDKit molecule from an Ouroboros molecule: MOL block with the bond table,
# or XYZ plus DetermineBonds() when there are no bonds
.rdkit_mol <- function(x, charge, fn) {
  Chem <- reticulate::import("rdkit.Chem", convert = TRUE)
  mol <- as_molecule(x)
  if (any(mol$ghost)) mol <- mol[!mol$ghost, ]
  b <- attr(mol, "bonds")
  if (!is.null(b) && nrow(b) > 0) {
    m <- Chem$MolFromMolBlock(write_sdf(mol), removeHs = FALSE)
    if (is.null(m)) stop(fn, ": RDKit could not read the molecule (bond orders or ",
                         "charges inconsistent?).", call. = FALSE)
  } else {
    if (is.null(charge)) charge <- sum(mol$formal_charge)
    m <- Chem$MolFromXYZBlock(write_xyz(mol))
    if (is.null(m)) stop(fn, ": RDKit could not read the coordinates.", call. = FALSE)
    rdDetermineBonds <- reticulate::import("rdkit.Chem.rdDetermineBonds")
    ok <- tryCatch({
      rdDetermineBonds$DetermineBonds(m, charge = as.integer(charge))
      TRUE
    }, error = function(e) conditionMessage(e))
    if (!isTRUE(ok)) stop(fn, ": RDKit could not assign bonds from the coordinates ",
                          "(total charge ", charge, "): ", ok, call. = FALSE)
  }
  Chem$AssignStereochemistryFrom3D(m)
  m
}

# Embed, optimise and convert an RDKit molecule (shared by the SMILES and InChI paths)
.rdkit_3d <- function(m, seed, forcefield, max_iters, title, fn, input, props) {
  Chem <- reticulate::import("rdkit.Chem", convert = TRUE)
  AllChem <- reticulate::import("rdkit.Chem.AllChem", convert = TRUE)
  m <- Chem$AddHs(m)
  params <- AllChem$ETKDGv3()
  params$randomSeed <- as.integer(seed)
  if (AllChem$EmbedMolecule(m, params) != 0L) {
    stop(fn, ": RDKit could not embed 3-D coordinates for \"", input, "\".",
         call. = FALSE)
  }
  used <- forcefield
  if (forcefield == "MMFF" && !isTRUE(AllChem$MMFFHasAllMoleculeParams(m))) used <- "UFF"
  if (used == "MMFF") AllChem$MMFFOptimizeMolecule(m, maxIters = as.integer(max_iters))
  if (used == "UFF") AllChem$UFFOptimizeMolecule(m, maxIters = as.integer(max_iters))
  cip <- tryCatch({
    reticulate::import("rdkit.Chem.rdCIPLabeler")$AssignCIPLabels(m)
    labs <- character()
    for (i in seq_len(m$GetNumBonds()) - 1L) {
      b <- m$GetBondWithIdx(i)
      if (b$HasProp("_CIPCode")) labs <- c(labs, b$GetProp("_CIPCode"))
    }
    for (i in seq_len(m$GetNumAtoms()) - 1L) {
      a <- m$GetAtomWithIdx(i)
      if (a$HasProp("_CIPCode")) labs <- c(labs, a$GetProp("_CIPCode"))
    }
    labs
  }, error = function(e) character())
  inchi <- tryCatch(.rdkit_quiet(Chem$MolToInchi(m)), error = function(e) NA_character_)
  key <- tryCatch(.rdkit_quiet(Chem$MolToInchiKey(m)), error = function(e) NA_character_)
  mol <- read_sdf(Chem$MolToMolBlock(m))
  attr(mol, "title") <- title
  attr(mol, "properties") <- c(props, list(inchi = inchi, inchikey = key,
                                           forcefield = used, cip = cip))
  mol
}

# Evaluate with RDKit warnings off (InChI reports e.g. "Proton(s) added/removed")
.rdkit_quiet <- function(expr) {
  lg <- reticulate::import("rdkit.RDLogger")
  lg$DisableLog("rdApp.warning")
  on.exit(lg$EnableLog("rdApp.warning"))
  expr
}

.has_rdkit <- function() reticulate::py_module_available("rdkit")

.need_rdkit <- function(fn = "smiles_molecule()") {
  if (!requireNamespace("reticulate", quietly = TRUE)) {
    stop(fn, " needs the 'reticulate' package.", call. = FALSE)
  }
  if (isTRUE(.has_rdkit())) return(invisible(TRUE))
  py <- tryCatch(reticulate::py_config()$python, error = function(e) "unknown")
  stop(fn, " needs the Python package 'rdkit', which is missing from ",
       "the Python used by reticulate (", py, ").\n",
       "* reticulate's managed environment (RETICULATE_PYTHON not set): run ",
       "reticulate::py_require(\"rdkit\") and try again.\n",
       "* Your own Python (RETICULATE_PYTHON, conda or virtualenv): install it ",
       "there (pip install rdkit, or conda install -c conda-forge rdkit, or ",
       "reticulate::py_install(\"rdkit\")) and restart R.", call. = FALSE)
}
