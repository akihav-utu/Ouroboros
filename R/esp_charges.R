#' Atomic charges fitted to the electrostatic potential
#'
#' Merz-Kollman (Singh and Kollman, 1984) charges: the molecular
#' electrostatic potential ([mep_points()]) is computed on points on
#' spheres of `shells` times the van der Waals radius around each atom
#' (points inside another atom's sphere of the same shell are dropped), and
#' atomic point charges are fitted to it by least squares with the total
#' charge fixed. With `dipole = TRUE` the charges also reproduce the dipole
#' moment of the density exactly. Unlike Mulliken charges, ESP charges hardly
#' depend on the basis set, but buried atoms (such as the carbon of CH4) are
#' poorly determined by the potential outside the molecule.
#'
#' @param mf A converged mean-field object (or a `Mole` with `dm`).
#' @param dm Density matrix instead of `mf`'s (e.g. a CCSD density).
#' @param shells Radii of the point shells relative to the van der Waals
#'   radii.
#' @param density Points per square Angstrom on each shell.
#' @param radii Named van der Waals radii (Angstrom) replacing the defaults
#'   (Merz-Kollman: H 1.20, C 1.50, N 1.50, O 1.40, F 1.35, others Bondi).
#' @param dipole Also constrain the charges to the dipole moment.
#' @return A numeric vector with one charge per atom, named by the atom
#'   labels, with attributes `rms` (root-mean-square error of the fitted
#'   potential, Hartree per unit charge), `rrms` (relative to the rms
#'   potential), `n_points`, and `points` (data frame `x`, `y`, `z` in
#'   Angstrom, `V` and `V_fit`).
#' @seealso [atomic_charges()], [addAtomValues()].
#' @examples
#' \dontrun{
#' library(RPySCF)
#' mol <- gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
#'              basis = "aug-cc-pVDZ", verbose = 0)
#' mf <- dft_RKS(mol, xc = "b3lyp")
#' mf$kernel()
#' esp_charges(mf)
#' }
#' @export
esp_charges <- function(mf, dm = NULL, shells = c(1.4, 1.6, 1.8, 2.0), density = 1,
                        radii = NULL, dipole = FALSE) {
  mol <- .as_mole(mf)
  m <- as_molecule(mol)
  xyz <- cbind(m$x, m$y, m$z)
  r_vdw <- .mk_radius(m$symbol)
  if (!is.null(radii)) {
    hit <- m$symbol %in% names(radii)
    r_vdw[hit] <- radii[m$symbol[hit]]
  }
  P <- .esp_points(xyz, r_vdw, shells, density)
  V <- mep_points(mf, P, dm = dm)
  # distances in Bohr: the potential is in Hartree per unit charge
  D <- sqrt(outer(P[, 1], xyz[, 1], "-")^2 + outer(P[, 2], xyz[, 2], "-")^2 +
              outer(P[, 3], xyz[, 3], "-")^2) / .BOHR
  Inv <- 1 / D
  n <- ncol(Inv)
  A <- crossprod(Inv)
  b <- crossprod(Inv, V)
  Q <- as.numeric(mol$charge)
  C <- matrix(1, 1, n)
  d <- Q
  if (dipole) {
    mu <- if (is.null(dm)) as.vector(mf$dip_moment(unit = "AU", verbose = 0L)) else
      .dipole_au(mol, dm)
    C <- rbind(C, t(xyz / .BOHR))
    # nuclear charges do not enter: sum q R = mu for a neutral or charged
    # molecule with the origin at (0, 0, 0)
    d <- c(d, mu)
  }
  K <- rbind(cbind(A, t(C)), cbind(C, matrix(0, nrow(C), nrow(C))))
  rhs <- c(b, d)
  sol <- .pinv(K) %*% rhs        # redundant constraints for planar or linear molecules
  q <- sol[seq_len(n)]
  V_fit <- as.vector(Inv %*% q)
  out <- stats::setNames(q, m$label)
  attr(out, "rms") <- sqrt(mean((V - V_fit)^2))
  attr(out, "rrms") <- sqrt(sum((V - V_fit)^2) / sum(V^2))
  attr(out, "n_points") <- nrow(P)
  attr(out, "points") <- data.frame(x = P[, 1], y = P[, 2], z = P[, 3], V = V, V_fit = V_fit)
  out
}

# Merz-Kollman radii (Angstrom); Bondi radii for other elements
.mk_radius <- function(symbol) {
  r <- c(H = 1.20, C = 1.50, N = 1.50, O = 1.40, F = 1.35, P = 1.80, S = 1.75, Cl = 1.70)
  out <- unname(r[symbol])
  out[is.na(out)] <- .vdw_radius(symbol[is.na(out)])
  out
}

# Points on spheres around the atoms (Fibonacci lattice, `density` per A^2),
# keeping those outside every atom's sphere of the same shell
.esp_points <- function(xyz, r_vdw, shells, density) {
  out <- list()
  for (s in shells) {
    for (a in seq_len(nrow(xyz))) {
      R <- s * r_vdw[a]
      k <- max(8L, round(4 * pi * R^2 * density))
      i <- seq_len(k) - 0.5
      cz <- 1 - 2 * i / k
      phi <- pi * (1 + sqrt(5)) * i
      u <- cbind(sqrt(1 - cz^2) * cos(phi), sqrt(1 - cz^2) * sin(phi), cz)
      p <- sweep(R * u, 2, xyz[a, ], "+")
      dist <- sqrt(outer(p[, 1], xyz[, 1], "-")^2 + outer(p[, 2], xyz[, 2], "-")^2 +
                     outer(p[, 3], xyz[, 3], "-")^2)
      keep <- apply(sweep(dist, 2, s * r_vdw, "-") >= -1e-8, 1, all)
      out[[length(out) + 1]] <- p[keep, , drop = FALSE]
    }
  }
  P <- do.call(rbind, out)
  colnames(P) <- c("x", "y", "z")
  P
}

.pinv <- function(M, tol = 1e-10) {
  s <- svd(M)
  d <- ifelse(s$d > tol * max(s$d), 1 / s$d, 0)
  s$v %*% (d * t(s$u))
}

# Dipole moment (atomic units, origin at 0) of a density matrix
.dipole_au <- function(mol, dm) {
  dm <- as.matrix(if (length(dim(dm)) == 3) dm[1, , ] + dm[2, , ] else dm)
  r <- reticulate::py_to_r(mol$intor_symmetric("int1e_r", comp = 3L))
  el <- vapply(1:3, function(k) sum(r[k, , ] * dm), 0)
  Z <- as.vector(mol$atom_charges())
  R <- mol$atom_coords()
  colSums(R * Z) - el
}
