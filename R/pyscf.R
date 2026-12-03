#' Molecules from PySCF objects
#'
#' Converts a PySCF `Mole` (or `pbc` `Cell`) created with 'RPySCF', or any
#' PySCF object with a `mol` attribute (SCF, CC, CASSCF, ...), to an
#' `ouroboros_molecule`. Coordinates come from
#' `mol$atom_coords(unit = "Angstrom")`, element symbols from
#' `mol$atom_pure_symbol(i)` and labels from `mol$atom_symbol(i)`. PySCF has
#' no bonds; they are guessed when needed ([guess_bonds()]).
#'
#' @param x A PySCF object.
#' @param ... Unused.
#' @return An `ouroboros_molecule`.
#' @name as_molecule_pyscf
#' @method as_molecule pyscf.gto.mole.Mole
#' @export
as_molecule.pyscf.gto.mole.Mole <- function(x, ...) {
  ids <- seq_len(x$natm) - 1L
  xyz <- matrix(x$atom_coords(unit = "Angstrom"), ncol = 3)
  sym <- vapply(ids, function(i) x$atom_pure_symbol(i), "")
  lab <- vapply(ids, function(i) x$atom_symbol(i), "")
  molecule(sym, xyz[, 1], xyz[, 2], xyz[, 3], label = lab)
}

#' @rdname as_molecule_pyscf
#' @method as_molecule python.builtin.object
#' @export
as_molecule.python.builtin.object <- function(x, ...) {
  if (!reticulate::py_has_attr(x, "mol")) {
    stop("as_molecule: this Python object is neither a PySCF Mole nor has a ",
         "'mol' attribute.", call. = FALSE)
  }
  as_molecule(x$mol)
}

#' Orbital numbers from names
#'
#' Translates `"HOMO"`, `"LUMO"`, `"HOMO-1"`, `"LUMO+2"`, ... to the column
#' of `mf$mo_coeff` (an R column number, i.e. PySCF's 0-based orbital index
#' + 1), using `mf$mo_occ`. For unrestricted results (`UHF`, `UKS`), `spin`
#' selects the alpha or beta orbitals; for restricted open-shell results
#' (`ROHF`, `ROKS`) the beta HOMO is the highest doubly occupied orbital.
#' Numbers are returned unchanged.
#'
#' @param mf A PySCF mean-field object (or any object with `mo_occ`).
#' @param orbital An orbital name or an R column number.
#' @param spin `"alpha"` or `"beta"`.
#' @return An integer: the R column number of the orbital.
#' @examples
#' \dontrun{
#' mf <- RPySCF::scf_RHF(RPySCF::gto_M(atom = "H 0 0 0; F 0 0 0.92",
#'                                     basis = "sto-3g", verbose = 0))
#' mf$kernel()
#' orbital_index(mf, "HOMO")   # 5
#' orbital_index(mf, "LUMO")   # 6
#' }
#' @export
orbital_index <- function(mf, orbital = "HOMO", spin = c("alpha", "beta")) {
  spin <- match.arg(spin)
  if (is.numeric(orbital)) return(as.integer(orbital))
  occ <- .mo_occ(mf, spin)
  o <- toupper(gsub("\\s", "", orbital))
  m <- regmatches(o, regexec("^(HOMO|LUMO)([+-][0-9]+)?$", o))[[1]]
  if (!length(m)) {
    stop("orbital_index: use a column number or a name such as \"HOMO\", ",
         "\"LUMO\", \"HOMO-1\" or \"LUMO+1\".", call. = FALSE)
  }
  occupied <- which(occ > 0)
  virtual <- which(occ <= 0)
  base <- if (m[2] == "HOMO") max(occupied) else min(virtual)
  if (!is.finite(base)) {
    stop("orbital_index: there is no ", m[2], ".", call. = FALSE)
  }
  idx <- base + if (nzchar(m[3])) as.integer(m[3]) else 0L
  if (idx < 1 || idx > length(occ)) {
    stop("orbital_index: ", orbital, " is outside 1..", length(occ), ".",
         call. = FALSE)
  }
  as.integer(idx)
}

#' Cube files with PySCF's cubegen
#'
#' Thin wrappers of `pyscf.tools.cubegen.orbital`, `.density` and `.mep`,
#' with PySCF's argument names and defaults. They write a Gaussian cube file
#' (grid in Bohr) that [read_cube()], [addCube()] or any other program can
#' read. They need 'RPySCF' and a Python with PySCF.
#'
#' @param mol A PySCF `Mole` (an SCF object is replaced by its `mol`).
#' @param outfile Path of the cube file to write.
#' @param coeff Orbital coefficients in the AO basis: one column of
#'   `mo_coeff`, e.g. `mf$mo_coeff[, orbital_index(mf, "HOMO")]`.
#' @param dm Density matrix in the AO basis (2-D). For unrestricted results
#'   use `dm[1, , ] + dm[2, , ]` (total) or `dm[1, , ] - dm[2, , ]` (spin).
#' @param nx,ny,nz Number of grid points per axis.
#' @param resolution Grid spacing in Bohr; overrides `nx`, `ny`, `nz`.
#' @param margin Space around the molecule in Bohr.
#' @return `outfile`, invisibly.
#' @seealso [addOrbital()], [addDensity()], [molden_from_scf()].
#' @export
cubegen_orbital <- function(mol, outfile, coeff, nx = 80, ny = 80, nz = 80,
                            resolution = NULL, margin = 3.0) {
  .cubegen("orbital", mol, outfile, as.numeric(coeff), nx, ny, nz,
           resolution, margin)
}

#' @rdname cubegen_orbital
#' @export
cubegen_density <- function(mol, outfile, dm, nx = 80, ny = 80, nz = 80,
                            resolution = NULL, margin = 3.0) {
  .cubegen("density", mol, outfile, .as_2d(dm), nx, ny, nz, resolution, margin)
}

#' @rdname cubegen_orbital
#' @export
cubegen_mep <- function(mol, outfile, dm, nx = 80, ny = 80, nz = 80,
                        resolution = NULL, margin = 3.0) {
  .cubegen("mep", mol, outfile, .as_2d(dm), nx, ny, nz, resolution, margin)
}

#' Molden files with PySCF
#'
#' Wrappers of `pyscf.tools.molden.from_scf` and `.from_mo`, with PySCF's
#' argument names and defaults. Molden files hold the geometry, basis set and
#' orbitals, and are read by many viewers (Jmol, Avogadro, IboView, ...).
#'
#' @param mf A PySCF SCF object.
#' @param mol A PySCF `Mole`.
#' @param filename Path of the molden file.
#' @param mo_coeff Orbital coefficients (AO x MO matrix).
#' @param spin `"Alpha"` or `"Beta"`, written to the file.
#' @param symm,ene,occ Optional orbital symmetry labels, energies and
#'   occupations.
#' @param ignore_h Passed to PySCF (drop high angular momentum functions
#'   that molden cannot represent).
#' @return `filename`, invisibly.
#' @export
molden_from_scf <- function(mf, filename, ignore_h = TRUE) {
  .pyscf_tools("molden")$from_scf(mf, filename, ignore_h = ignore_h)
  invisible(filename)
}

#' @rdname molden_from_scf
#' @export
molden_from_mo <- function(mol, filename, mo_coeff, spin = "Alpha", symm = NULL,
                           ene = NULL, occ = NULL, ignore_h = TRUE) {
  .pyscf_tools("molden")$from_mo(.as_mole(mol), filename, mo_coeff,
                                 spin = spin, symm = symm, ene = ene, occ = occ,
                                 ignore_h = ignore_h)
  invisible(filename)
}

# ---- internal helpers -------------------------------------------------------

.need_rpyscf <- function() {
  if (!requireNamespace("RPySCF", quietly = TRUE)) {
    stop("this function needs the 'RPySCF' package.", call. = FALSE)
  }
  if (!isTRUE(RPySCF::pyscf_available())) {
    stop("PySCF is not available in the Python used by reticulate; ",
         "see ?RPySCF.", call. = FALSE)
  }
}

.pyscf_tools <- function(module) {
  .need_rpyscf()
  RPySCF::pyscf_import(paste0("tools.", module))
}

.is_mole <- function(x) inherits(x, "pyscf.gto.mole.Mole")

.as_mole <- function(x) {
  if (.is_mole(x)) return(x)
  if (is.list(x) && !is.data.frame(x) && .is_mole(x$mol)) return(x$mol)
  if (inherits(x, "python.builtin.object") && reticulate::py_has_attr(x, "mol")) {
    return(x$mol)
  }
  stop("expected a PySCF Mole or an object with a 'mol' attribute.",
       call. = FALSE)
}

.as_2d <- function(dm) {
  if (length(dim(dm)) == 3) {
    stop("'dm' has two spin components; give dm[1, , ] + dm[2, , ] (total) ",
         "or dm[1, , ] - dm[2, , ] (spin).", call. = FALSE)
  }
  dm
}

.cubegen <- function(what, mol, outfile, x, nx, ny, nz, resolution, margin) {
  cg <- .pyscf_tools("cubegen")
  mol <- .as_mole(mol)
  if (what == "mep" && isTRUE(mol$cart)) return(.cubegen_mep_cart(cg, mol, outfile, x, nx, ny,
                                                                   nz, resolution, margin))
  cg[[what]](mol, outfile, x, nx = as.integer(nx),
             ny = as.integer(ny), nz = as.integer(nz),
             resolution = resolution, margin = as.numeric(margin))
  invisible(outfile)
}

# cubegen.mep with a Cartesian basis (mol.cart = True): PySCF's 3-centre
# integrals refuse a Cartesian mol with the spherical point-charge 'fakemol'.
# The point charges are s functions, the same in both conventions, so the
# fakemol is marked Cartesian for the duration of the call.
.cubegen_mep_cart <- function(cg, mol, outfile, x, nx, ny, nz, resolution, margin) {
  py <- reticulate::py_run_string(paste(
    "def _ouroboros_mep_cart(cubegen, mol, outfile, dm, nx, ny, nz, resolution, margin):",
    "    from pyscf import gto",
    "    orig = gto.fakemol_for_charges",
    "    def fake(coords, expn=1e16):",
    "        m = orig(coords, expn)",
    "        m.cart = True",
    "        return m",
    "    gto.fakemol_for_charges = fake",
    "    try:",
    "        return cubegen.mep(mol, outfile, dm, nx=nx, ny=ny, nz=nz,",
    "                           resolution=resolution, margin=margin)",
    "    finally:",
    "        gto.fakemol_for_charges = orig",
    sep = "\n"), local = TRUE, convert = FALSE)
  py[["_ouroboros_mep_cart"]](cg, mol, outfile, x, nx = as.integer(nx), ny = as.integer(ny),
                              nz = as.integer(nz), resolution = resolution,
                              margin = as.numeric(margin))
  invisible(outfile)
}

.mo_occ <- function(mf, spin = "alpha") {
  occ <- mf$mo_occ
  if (is.list(occ)) occ <- do.call(rbind, lapply(occ, as.vector))
  if (is.matrix(occ) && nrow(occ) == 2) {
    return(as.vector(occ[if (spin == "alpha") 1 else 2, ]))
  }
  occ <- as.vector(occ)
  if (spin == "beta") occ <- ifelse(occ > 1, 1, 0)
  occ
}

.mo_coeff <- function(mf, spin = "alpha") {
  C <- mf$mo_coeff
  s <- if (spin == "alpha") 1 else 2
  if (is.list(C)) return(C[[s]])
  if (length(dim(C)) == 3) return(C[s, , ])
  C
}

#' Load a molden file with PySCF
#'
#' Wrapper of `pyscf.tools.molden.load`. Molden files are written by many
#' programs (ORCA, Psi4, Molpro, Q-Chem, Turbomole via tm2molden, ...), so
#' this is the route to show their orbitals: the result can be given to
#' [addOrbital()], [addDensity()], [orbital_index()] and [mo_table()] in place
#' of a PySCF mean-field object. Needs 'RPySCF'.
#'
#' @param moldenfile Path of the molden file.
#' @return A list of class `pyscf_molden` with PySCF's names: `mol` (a PySCF
#'   `Mole`), `mo_energy`, `mo_coeff`, `mo_occ`, `irrep_labels`, `spins`. For
#'   unrestricted files `mo_energy`, `mo_coeff` and `mo_occ` are lists of
#'   alpha and beta parts.
#' @export
molden_load <- function(moldenfile) {
  if (!file.exists(moldenfile)) stop("file not found: ", moldenfile, call. = FALSE)
  res <- .pyscf_tools("molden")$load(moldenfile)
  out <- list(mol = res[[1]], mo_energy = res[[2]], mo_coeff = res[[3]],
              mo_occ = res[[4]], irrep_labels = res[[5]], spins = res[[6]])
  class(out) <- "pyscf_molden"
  out
}

#' @export
as_molecule.pyscf_molden <- function(x, ...) as_molecule(x$mol)

#' @export
print.pyscf_molden <- function(x, ...) {
  m <- as_molecule(x$mol)
  nmo <- if (is.list(x$mo_coeff)) ncol(x$mo_coeff[[1]]) else ncol(x$mo_coeff)
  cat("<pyscf_molden> ", .hill_formula(m$symbol), ", ", nrow(m), " atoms, ",
      x$mol$nao_nr(), " AOs, ", nmo, " orbitals",
      if (is.list(x$mo_coeff)) " (alpha and beta)" else "", "\n", sep = "")
  invisible(x)
}

#' Atomic charges and spin populations
#'
#' `atomic_charges()` returns Mulliken charges (`mf$mulliken_pop()`),
#' Mulliken charges on meta-Lowdin orthogonalised AOs (`mf$mulliken_meta()`,
#' PySCF's recommended population analysis), or charges from intrinsic
#' atomic orbitals (IAO; Knizia 2013: the occupied orbitals expressed in
#' a minimal basis of polarised atomic orbitals, `pyscf.lo.iao`), which
#' hardly depend on the basis set. For charges fitted to the electrostatic
#' potential see [esp_charges()]. `spin_populations()` returns the
#' Mulliken spin population of each atom of an open-shell result
#' (`pyscf.scf.uhf.mulliken_spin_pop`). Both need 'RPySCF'.
#'
#' @param mf A PySCF mean-field object.
#' @param method `"mulliken"`, `"meta_lowdin"` or `"iao"`.
#' @return A numeric vector with one value per atom, named by the atom
#'   labels.
#' @seealso [addAtomValues()].
#' @export
atomic_charges <- function(mf, method = c("mulliken", "meta_lowdin", "iao")) {
  method <- match.arg(method)
  if (method == "iao") {
    py <- reticulate::py_run_string(paste(
      "def _ouroboros_iao_charges(mf):",
      "    import numpy as np",
      "    from pyscf.lo import iao, orth",
      "    mol = mf.mol",
      "    s = mol.intor_symmetric('int1e_ovlp')",
      "    pmol = iao.reference_mol(mol)",
      "    atom = np.array([a[0] for a in pmol.ao_labels(fmt=False)])",
      "    C, occ = np.asarray(mf.mo_coeff), np.asarray(mf.mo_occ)",
      "    dm = np.asarray(mf.make_rdm1())",
      "    if C.ndim == 2:",
      "        sets = [(C, occ, dm.sum(axis=0) if dm.ndim == 3 else dm)]",
      "    else:",
      "        sets = [(C[k], occ[k], dm[k]) for k in (0, 1)]",
      "    pop = np.zeros(mol.natm)",
      "    for c, o, d in sets:",
      "        a = orth.vec_lowdin(iao.iao(mol, c[:, o > 0]), s)",
      "        p = np.diag(a.T @ s @ d @ s @ a)",
      "        pop += np.bincount(atom, weights=p, minlength=mol.natm)",
      "    return mol.atom_charges() - pop",
      sep = "\n"), local = TRUE, convert = FALSE)
    q <- reticulate::py_to_r(py[["_ouroboros_iao_charges"]](mf))
    return(stats::setNames(as.vector(q), as_molecule(mf)$label))
  }
  res <- if (method == "mulliken") mf$mulliken_pop(verbose = 0L) else
    mf$mulliken_meta(verbose = 0L)
  stats::setNames(as.vector(res[[2]]), as_molecule(mf)$label)
}

#' @rdname atomic_charges
#' @export
spin_populations <- function(mf) {
  .need_rpyscf()
  dm <- .make_rdm1(mf)
  if (length(dim(dm)) != 3) {
    stop("spin populations need an open-shell result (UHF, ROHF, UKS, ...).",
         call. = FALSE)
  }
  uhf <- RPySCF::pyscf_import("scf.uhf")
  res <- uhf$mulliken_spin_pop(.as_mole(mf), dm, verbose = 0L)
  stats::setNames(as.vector(res[[2]]), as_molecule(mf)$label)
}

#' Harmonic vibrational analysis
#'
#' Wrapper of `pyscf.hessian.thermo.harmonic_analysis`. The Hessian is
#' computed with `mf$Hessian()$kernel()` unless given. Needs 'RPySCF'.
#'
#' @param mf A converged PySCF mean-field object (at a stationary point).
#' @param hess Hessian array `[natm, natm, 3, 3]` in atomic units.
#' @param exclude_trans,exclude_rot Remove translations and rotations
#'   (PySCF's arguments).
#' @param imaginary_freq PySCF's argument. Ouroboros' default `FALSE` gives
#'   imaginary frequencies as negative numbers instead of complex numbers.
#' @return A list with PySCF's names, e.g. `freq_wavenumber` (cm^-1),
#'   `norm_mode` (array `[mode, atom, xyz]`), `reduced_mass`,
#'   `force_const_dyne`; plus `mol`.
#' @seealso [addNormalMode()].
#' @export
harmonic_analysis <- function(mf, hess = NULL, exclude_trans = TRUE,
                              exclude_rot = TRUE, imaginary_freq = FALSE) {
  .need_rpyscf()
  mol <- .as_mole(mf)
  if (is.null(hess)) hess <- mf$Hessian()$kernel()
  thermo <- RPySCF::pyscf_import("hessian.thermo")
  res <- thermo$harmonic_analysis(mol, hess, exclude_trans = exclude_trans,
                                  exclude_rot = exclude_rot,
                                  imaginary_freq = imaginary_freq)
  res$norm_mode <- array(res$norm_mode, dim = dim(res$norm_mode))
  res$freq_wavenumber <- as.vector(res$freq_wavenumber)
  res$mol <- mol
  res
}

#' Geometry optimisation with a trajectory
#'
#' Optimises the geometry with one of PySCF's optimiser interfaces and
#' records the geometry, energy and gradient of every step through its
#' `callback`:
#'
#' * `solver = "geomeTRIC"`: `pyscf.geomopt.geometric_solver`, with
#'   translation-rotation internal coordinates (Wang and Song, 2016);
#' * `solver = "berny"`: `pyscf.geomopt.berny_solver`, PyBerny's
#'   implementation of the Berny algorithm (Schlegel, 1982) in redundant
#'   internal coordinates.
#'
#' Needs 'RPySCF' and the optimiser's Python package, which is not installed
#' with PySCF: `geometric` (geomeTRIC) or `pyberny` (PyBerny, imported as
#' `berny`).
#'
#' * with reticulate's managed environment (the default when
#'   `RETICULATE_PYTHON` is not set): `reticulate::py_require("geometric")`
#'   or `reticulate::py_require("pyberny")`;
#' * with your own Python (`RETICULATE_PYTHON`, a conda or virtual
#'   environment): install it there, e.g. `pip install geometric pyberny`,
#'   or `reticulate::py_install("pyberny")`, then restart R.
#'
#' Convergence thresholds are passed through `...` with the optimiser's own
#' names: for geomeTRIC `convergence_energy`, `convergence_grms`,
#' `convergence_gmax`, `convergence_drms`, `convergence_dmax`; for PyBerny
#' `gradientmax`, `gradientrms`, `stepmax`, `steprms`.
#'
#' @param mf A PySCF mean-field (or other gradient-capable) object.
#' @param maxsteps Maximum number of optimisation steps.
#' @param verbose Show the optimiser's log. By default it is captured and
#'   returned in the `log` element.
#' @param solver `"geomeTRIC"` (default) or `"berny"`.
#' @param grid_response For Kohn-Sham (DFT) results: include the response of
#'   the integration grid in the nuclear gradient (PySCF's
#'   `grid_response`). The grid points move with the atoms, and PySCF's
#'   default gradient leaves out the resulting terms. For most functionals
#'   the difference is small, but for grid-sensitive meta-GGAs such as SCAN
#'   the gradient without it can be so inconsistent with the energy that
#'   the optimisation does not converge.
#' @param ... Further arguments of the solver's `kernel()` (e.g.
#'   `constraints` for geomeTRIC, or convergence thresholds).
#' @return A list with `frames` (a list of `ouroboros_molecule`, one per
#'   step, for [addTrajectory()] or [write_xyz()]), `energy` (Hartree, one per
#'   step), `gradient` (norm of the nuclear gradient, Hartree/Bohr, one per
#'   step), `mol` (the optimised PySCF `Mole`), `solver` and `log` (the
#'   optimiser's output when `verbose = FALSE`) and `converged` (whether
#'   the optimiser met its convergence criteria within `maxsteps`; a
#'   warning is given when it did not).
#' @seealso [plot_geomopt_history()].
#' @references L.-P. Wang and C. Song, Geometry optimization made simple with
#'   translation and rotation coordinates, J. Chem. Phys. 144, 214108 (2016).
#'   \doi{10.1063/1.4952956}
#'
#'   H. B. Schlegel, Optimization of equilibrium geometries and transition
#'   structures, J. Comput. Chem. 3, 214-218 (1982). \doi{10.1002/jcc.540030212}
#' @export
geomopt_trajectory <- function(mf, maxsteps = 100, verbose = FALSE,
                               solver = c("geomeTRIC", "berny"),
                               grid_response = FALSE, ...) {
  solver <- match.arg(solver)
  .need_rpyscf()
  target <- mf
  if (isTRUE(grid_response)) {
    if (!reticulate::py_has_attr(mf, "grids")) {
      stop("grid_response = TRUE needs a Kohn-Sham (DFT) result with an integration grid.",
           call. = FALSE)
    }
    target <- mf$nuc_grad_method()
    target$grid_response <- TRUE
  }
  if (solver == "geomeTRIC") .need_geometric() else .need_berny()
  frames <- list()
  energy <- numeric()
  gradient <- numeric()
  cb <- function(envs) {
    m <- as_molecule(envs[["mol"]])
    attr(m, "title") <- sprintf("step %d E = %.10f", length(frames) + 1L,
                                as.numeric(envs[["energy"]]))
    frames[[length(frames) + 1L]] <<- m
    energy[length(energy) + 1L] <<- as.numeric(envs[["energy"]])
    g <- envs[["gradients"]]
    gradient[length(gradient) + 1L] <<- if (is.null(g)) NA_real_ else sqrt(sum(as.numeric(g)^2))
    invisible(NULL)
  }
  gs <- RPySCF::pyscf_import(if (solver == "geomeTRIC") "geomopt.geometric_solver"
                             else "geomopt.berny_solver")
  mol <- NULL
  converged <- NA
  run <- function() {
    out <- gs$kernel(target, callback = cb, maxsteps = as.integer(maxsteps), ...)
    converged <<- isTRUE(as.logical(out[[1]]))
    mol <<- out[[2]]
  }
  log <- if (verbose) {
    run()
    NULL
  } else {
    reticulate::py_capture_output(run())
  }
  if (!isTRUE(converged)) {
    warning(sprintf("the %s optimisation did not converge in %d steps.", solver,
                    as.integer(maxsteps)), call. = FALSE)
  }
  list(frames = frames, energy = energy, gradient = gradient, mol = mol,
       solver = solver, log = log, converged = converged)
}

#' SCF iterations
#'
#' Runs `mf$kernel()` with a `callback` that records each SCF cycle. Needs
#' 'RPySCF'.
#'
#' @param mf A PySCF SCF object (not yet run, or run again).
#' @param ... Arguments of `mf$kernel()` (e.g. `dm0`).
#' @return A data frame with `cycle`, `e_tot` (Hartree), `delta_e`,
#'   `norm_gorb` (orbital gradient norm) and `norm_ddm` (density change),
#'   with attributes `converged` and `e_tot`.
#' @seealso [plot_scf_history()].
#' @export
scf_history <- function(mf, ...) {
  rows <- list()
  cb <- function(envs) {
    g <- function(k) { v <- envs[[k]]; if (is.null(v)) NA_real_ else as.numeric(v) }
    rows[[length(rows) + 1L]] <<- c(e_tot = g("e_tot"), norm_gorb = g("norm_gorb"),
                                    norm_ddm = g("norm_ddm"))
    invisible(NULL)
  }
  old <- mf$callback
  mf$callback <- cb
  on.exit(mf$callback <- old)
  e <- mf$kernel(...)
  h <- as.data.frame(do.call(rbind, rows))
  h <- data.frame(cycle = seq_len(nrow(h)), e_tot = h$e_tot,
                  delta_e = c(NA, diff(h$e_tot)), norm_gorb = h$norm_gorb,
                  norm_ddm = h$norm_ddm)
  attr(h, "converged") <- isTRUE(mf$converged)
  attr(h, "e_tot") <- as.numeric(e)
  h
}

.has_geometric <- function() reticulate::py_module_available("geometric")

.has_berny <- function() reticulate::py_module_available("berny")

.need_berny <- function() {
  if (isTRUE(.has_berny())) return(invisible(TRUE))
  py <- tryCatch(reticulate::py_config()$python, error = function(e) "unknown")
  stop("geomopt_trajectory(solver = \"berny\") needs the Python package 'pyberny' ",
       "(imported as berny), which is not installed with PySCF and is missing from ",
       "the Python used by reticulate (", py, ").\n",
       "* reticulate's managed environment (RETICULATE_PYTHON not set): run ",
       "reticulate::py_require(\"pyberny\") and try again.\n",
       "* Your own Python (RETICULATE_PYTHON, conda or virtualenv): install it ",
       "there (pip install pyberny, or reticulate::py_install(\"pyberny\")) and restart R.",
       call. = FALSE)
}

.need_geometric <- function() {
  if (isTRUE(.has_geometric())) return(invisible(TRUE))
  py <- tryCatch(reticulate::py_config()$python, error = function(e) "unknown")
  stop("geomopt_trajectory() needs the Python package 'geometric' (geomeTRIC), ",
       "which is not installed with PySCF and is missing from the Python used ",
       "by reticulate (", py, ").\n",
       "* reticulate's managed environment (RETICULATE_PYTHON not set): run ",
       "reticulate::py_require(\"geometric\") and try again.\n",
       "* Your own Python (RETICULATE_PYTHON, conda or virtualenv): install it ",
       "there (pip install geometric, or conda install -c conda-forge geometric, ",
       "or reticulate::py_install(\"geometric\")) and restart R.",
       call. = FALSE)
}

.make_rdm1 <- function(mf) {
  if (inherits(mf, "python.builtin.object")) return(mf$make_rdm1())
  C <- mf$mo_coeff
  occ <- mf$mo_occ
  if (is.list(C)) {
    dm <- array(0, c(2, nrow(C[[1]]), nrow(C[[1]])))
    for (s in 1:2) {
      o <- as.vector(occ[[s]])
      dm[s, , ] <- C[[s]] %*% (o * t(C[[s]]))
    }
    return(dm)
  }
  o <- as.vector(occ)
  C %*% (o * t(C))
}
