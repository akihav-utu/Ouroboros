#' Excitation densities
#'
#' `excitation_density()` gives the density matrix (AO basis) of an excited
#' state of a TDDFT, TDA or TDHF calculation (PySCF `td` object; restricted,
#' singlet): the unrelaxed **difference density** (excited minus ground
#' state; where an electron goes to and comes from, so it shows charge
#' transfer) or the **transition density** (its integral with the dipole
#' operator is the transition dipole, so it shows why a transition is bright
#' or dark). `addExcitationDensity()` draws it as positive and negative
#' isosurfaces.
#'
#' For the difference density, positive (electron gain in the excited state)
#' is the first colour and negative (loss) the second.
#'
#' @param td A PySCF TDDFT/TDA/TDHF object after `kernel()`.
#' @param state Excited state number (1 = lowest).
#' @param type `"difference"` or `"transition"`.
#' @inheritParams addDensity
#' @return `excitation_density()`: a matrix (AO basis).
#'   `addExcitationDensity()`: the widget, with the excitation energy (eV) in
#'   `attr(widget, "energy_ev")`.
#' @examples
#' \dontrun{
#' mol <- RPySCF::gto_M(atom = as_atom(pubchem_molecule("formaldehyde")), basis = "6-31g*")
#' mf <- RPySCF::dft_RKS(mol); mf$xc <- "b3lyp"; mf$kernel()
#' td <- mf$TDA(); td$nstates <- 3L; td$kernel()
#' NGLVieweR_mole(mf) |> addExcitationDensity(td, state = 1)
#' }
#' @export
excitation_density <- function(td, state = 1, type = c("difference", "transition")) {
  type <- match.arg(type)
  mf <- td$`_scf`
  occ <- .mo_occ(mf)
  C <- .mo_coeff(mf)
  if (length(dim(mf$mo_coeff)) == 3 || is.list(mf$mo_coeff)) {
    stop("excitation_density: only restricted (closed-shell) calculations.", call. = FALSE)
  }
  xy <- td$xy
  if (state < 1 || state > length(xy)) {
    stop("'state' must be from 1 to ", length(xy), ".", call. = FALSE)
  }
  X <- as.matrix(xy[[state]][[1]])
  Y <- xy[[state]][[2]]
  Y <- if (length(Y) == 1) matrix(0, nrow(X), ncol(X)) else as.matrix(Y)
  o <- which(occ > 0); v <- which(occ == 0)
  Co <- C[, o, drop = FALSE]; Cv <- C[, v, drop = FALSE]
  if (type == "transition") {
    # PySCF normalises restricted amplitudes to sum(X^2 - Y^2) = 1/2; the
    # spin-summed transition density is then 2 C_occ (X + Y) C_vir^T
    t <- 2 * Co %*% (X + Y) %*% t(Cv)
    (t + t(t)) / 2
  } else {
    2 * (Cv %*% (crossprod(X) + crossprod(Y)) %*% t(Cv) -
           Co %*% (tcrossprod(X) + tcrossprod(Y)) %*% t(Co))
  }
}

#' @rdname excitation_density
#' @export
addExcitationDensity <- function(NGLVieweR, td, state = 1, type = c("difference", "transition"),
                                 isolevel = 0.002, color = c("blue", "red"), opacity = 0.6,
                                 name = NULL, nx = 60, ny = 60, nz = 60, resolution = NULL,
                                 margin = 4, digits = 5, param = list(),
                                 material = NULL, theme = NULL) {
  type <- match.arg(type)
  if (missing(color)) color <- NULL
  if (missing(opacity)) opacity <- NULL
  d <- excitation_density(td, state, type)
  mol <- .as_mole(td$`_scf`)
  cube <- .cube_tempfile(cubegen_density, mol, d, nx, ny, nz, resolution, margin)
  w <- addCube(NGLVieweR, cube, isolevel = isolevel, sign = "both", color = color,
               opacity = opacity, name = name %||% sprintf("%s density, state %d", type, state),
               digits = digits, param = param, material = material, theme = theme)
  attr(w, "energy_ev") <- as.vector(td$e)[state] * .HARTREE2EV
  w
}

#' Table of excited states
#'
#' Describes each state of a restricted TDA, TDHF or TDDFT calculation
#' (PySCF `td` object after `kernel()`): its energy and oscillator
#' strength, the dominant orbital excitation \eqn{i \to a}{i -> a} and its
#' weight, the state symmetry (with `symmetry = TRUE` molecules: the
#' product of the irreps of the ground state, `i` and `a`, for a totally
#' symmetric ground state that of `i` and `a`; for D2h and its subgroups,
#' `NA` otherwise), and the **valence weight**
#' of the excited electron: the share of it in the span of a minimal basis
#' of atomic valence orbitals (PySCF's MINAO basis). Compact valence
#' orbitals such as \eqn{\pi^*}{pi*} have most of their weight there,
#' diffuse Rydberg orbitals very little; a weight below about 0.3 marks a
#' Rydberg state.
#'
#' @param td A converged restricted PySCF TDA/TDHF/TDDFT object.
#' @param valence_basis Minimal basis for the valence weight (`NULL` to
#'   skip it).
#' @return A data frame with one row per state: `state`, `spin`
#'   (`"singlet"` or `"triplet"`), `energy_Eh`, `energy_ev`, `f`
#'   (oscillator strength; `NA` for triplets), `symmetry`, `from`, `to`
#'   (1-based orbital numbers), `from_irrep`, `to_irrep`, `weight` (share of
#'   the dominant excitation in the excitation vector) and
#'   `valence_weight`.
#' @seealso [excitation_density()], [td_spectrum()].
#' @examples
#' \dontrun{
#' mol <- RPySCF::pyscf_M(atom = "C 0 0 0; O 0 0 1.205; H 0 0.9358 -0.5801; H 0 -0.9358 -0.5801",
#'                        basis = "aug-cc-pvdz", symmetry = TRUE, verbose = 0L)
#' mf <- RPySCF::dft_RKS(mol); mf$xc <- "b3lyp"; mf$kernel()
#' td <- mf$TDDFT(); td$nstates <- 6L; td$kernel()
#' excitation_table(td)
#' }
#' @export
excitation_table <- function(td, valence_basis = "minao") {
  mf <- td$`_scf`
  if (length(dim(mf$mo_coeff)) == 3 || is.list(mf$mo_coeff)) {
    stop("excitation_table: only restricted (closed-shell) calculations.", call. = FALSE)
  }
  mol <- mf$mol
  C <- mf$mo_coeff
  occ <- as.vector(mf$mo_occ)
  nocc <- sum(occ > 0)
  nmo <- ncol(C)
  symm <- reticulate::import("pyscf.symm", convert = TRUE)
  has_sym <- isTRUE(mol$symmetry) || (is.character(mol$symmetry) && nzchar(mol$symmetry))
  irr <- if (has_sym) unlist(symm$label_orb_symm(mol, mol$irrep_name, mol$symm_orb, C)) else
    rep(NA_character_, nmo)
  ids <- if (has_sym) stats::setNames(unlist(mol$irrep_id), unlist(mol$irrep_name))
  d2h_sub <- has_sym && mol$groupname %in% c("D2h", "C2h", "C2v", "D2", "Cs", "Ci", "C2", "C1")
  W <- if (!is.null(valence_basis)) .valence_projector(mf, valence_basis)
  singlet <- !identical(td$singlet, FALSE)
  e <- as.vector(td$e)
  f <- if (singlet) as.vector(td$oscillator_strength()) else rep(NA_real_, length(e))
  rows <- lapply(seq_along(e), function(k) {
    x <- as.matrix(td$xy[[k]][[1]])
    if (!is.matrix(x) || nrow(x) != nocc) x <- matrix(x, nocc)
    p <- which(abs(x) == max(abs(x)), arr.ind = TRUE)[1, ]
    i <- p[[1]]
    a <- nocc + p[[2]]
    # D2h and its subgroups: PySCF numbers the irreps so that a product is
    # the bitwise XOR of their ids
    sym <- if (has_sym && d2h_sub) {
      symm$irrep_id2name(mol$groupname, bitwXor(ids[[irr[i]]], ids[[irr[a]]]))
    } else NA_character_
    data.frame(state = k, spin = if (singlet) "singlet" else "triplet",
               energy_Eh = e[k], energy_ev = e[k] * .HARTREE2EV, f = f[k],
               symmetry = as.character(unlist(sym)), from = i, to = a,
               from_irrep = irr[i], to_irrep = irr[a],
               weight = x[i, a - nocc]^2 / sum(x^2),
               valence_weight = if (is.null(W)) NA_real_ else sum((x %*% W) * x) / sum(x^2))
  })
  do.call(rbind, rows)
}

# Projector onto a minimal valence basis in the virtual MO basis:
# W[a, b] = <a| P |b>, so that x W x^T is the valence weight of amplitudes x
.valence_projector <- function(mf, basis = "minao") {
  mol <- mf$mol
  gto <- reticulate::import("pyscf.gto", convert = TRUE)
  xyz <- mol$atom_coords()
  idx <- seq_len(mol$natm) - 1L
  sym <- vapply(idx, function(k) mol$atom_pure_symbol(k), "")
  real <- vapply(idx, function(k) mol$atom_charge(k), 0) > 0      # skip ghost atoms
  atom <- paste(sprintf("%s %.10f %.10f %.10f", sym[real], xyz[real, 1], xyz[real, 2],
                        xyz[real, 3]), collapse = "; ")
  mol_min <- gto$M(atom = atom, unit = "Bohr", basis = basis, verbose = 0L)
  Sx <- gto$intor_cross("int1e_ovlp", mol, mol_min)
  Cv <- mf$mo_coeff[, as.vector(mf$mo_occ) == 0, drop = FALSE]
  P <- Sx %*% solve(mol_min$intor("int1e_ovlp"), t(Sx))
  t(Cv) %*% P %*% Cv
}
