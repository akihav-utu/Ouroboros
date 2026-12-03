# Equations of state and densities of periodic calculations

#' Equation of state: equilibrium volume and bulk modulus
#'
#' Fits the third-order Birch-Murnaghan equation of state to energies at
#' several cell volumes,
#' \deqn{E(V) = E_0 + \frac{9 V_0 B_0}{16} \left\{ x^3 B_0' + x^2 \left[6 - 4 \left(\frac{V_0}{V}\right)^{2/3}\right] \right\},
#'   \quad x = \left(\frac{V_0}{V}\right)^{2/3} - 1.}{
#'   E(V) = E0 + 9 V0 B0 / 16 * (x^3 B0' + x^2 (6 - 4 (V0/V)^(2/3))), x = (V0/V)^(2/3) - 1.}
#' The equation is a cubic polynomial in \eqn{V^{-2/3}}, so the fit is a
#' linear least-squares fit; \eqn{V_0} is where its derivative vanishes,
#' \eqn{B_0 = V\,d^2E/dV^2} there, and \eqn{B_0' = dB/dP}.
#'
#' @param volume Cell volumes (Angstrom^3), at least 4, best 6-9 around the
#'   minimum (within about +-10 %).
#' @param energy Energies per cell (Eh).
#' @param atoms Atoms per cell, for the per-atom values.
#' @return An `ouroboros_eos` object: a list with `V0` (Angstrom^3 per cell),
#'   `E0` (Eh per cell), `B0` (GPa), `B0_prime`, `atoms`, `data` (the
#'   points), `coefficients` (of the polynomial in \eqn{V^{-2/3}}) and
#'   `rms` (fit residual, Eh); `predict(fit, volume)` gives energies.
#' @seealso [plot_eos()].
#' @examples
#' # Birch-Murnaghan points with V0 = 40, B0 = 0.06 Eh/A^3, B0' = 4
#' V <- seq(36, 44, by = 1)
#' x <- (40 / V)^(2/3) - 1
#' E <- -7.9 + 9 * 40 * 0.06 / 16 * (x^3 * 4 + x^2 * (6 - 4 * (40 / V)^(2/3)))
#' eos_fit(V, E, atoms = 2)
#' @export
eos_fit <- function(volume, energy, atoms = 1) {
  if (length(volume) != length(energy) || length(volume) < 4) {
    stop("eos_fit: give at least 4 volumes and as many energies.", call. = FALSE)
  }
  x <- volume^(-2/3)
  cf <- unname(stats::coef(stats::lm(energy ~ x + I(x^2) + I(x^3))))
  r <- polyroot(c(cf[2], 2 * cf[3], 3 * cf[4]))
  r <- Re(r[abs(Im(r)) < 1e-10])
  # the minimum: positive root with a positive second derivative, nearest the data
  r <- r[r > 0 & (2 * cf[3] + 6 * cf[4] * r) > 0]
  if (!length(r)) stop("eos_fit: no minimum in the fitted curve.", call. = FALSE)
  x0 <- r[which.min(abs(r - stats::median(x)))]
  V0 <- x0^(-3/2)
  E <- function(V) { x <- V^(-2/3); cf[1] + cf[2] * x + cf[3] * x^2 + cf[4] * x^3 }
  # second derivative in V through x = V^(-2/3)
  d2 <- function(V) {
    x <- V^(-2/3); xp <- (-2/3) * V^(-5/3); xpp <- (10/9) * V^(-8/3)
    (2 * cf[3] + 6 * cf[4] * x) * xp^2 + (cf[2] + 2 * cf[3] * x + 3 * cf[4] * x^2) * xpp
  }
  B <- function(V) V * d2(V)
  h <- V0 * 1e-4
  dB <- (B(V0 + h) - B(V0 - h)) / (2 * h)
  ehv_gpa <- 4359.744722               # 1 Eh / Angstrom^3 in GPa
  fit <- list(V0 = V0, E0 = E(V0), B0 = B(V0) * ehv_gpa,
              B0_prime = -dB / d2(V0), atoms = atoms,
              data = data.frame(volume = volume, energy = energy),
              coefficients = cf, rms = sqrt(mean((energy - E(volume))^2)))
  class(fit) <- "ouroboros_eos"
  fit
}

#' @export
predict.ouroboros_eos <- function(object, volume, ...) {
  x <- volume^(-2/3)
  cf <- object$coefficients
  cf[1] + cf[2] * x + cf[3] * x^2 + cf[4] * x^3
}

#' @export
print.ouroboros_eos <- function(x, ...) {
  cat("<ouroboros_eos> Birch-Murnaghan fit to ", nrow(x$data), " points\n",
      sprintf("  V0 = %.4f A^3 per cell (%.4f per atom), E0 = %.6f Eh per cell\n",
              x$V0, x$V0 / x$atoms, x$E0),
      sprintf("  B0 = %.1f GPa, B0' = %.2f, rms residual %.2g Eh\n", x$B0, x$B0_prime, x$rms),
      sep = "")
  invisible(x)
}

#' Plot an equation of state
#'
#' The energies of [eos_fit()] (points) and the fitted Birch-Murnaghan curve,
#' relative to the minimum, in meV per atom, against the volume per atom or
#' (with `lattice`) a lattice constant. The minimum is marked dashed, an
#' experimental value (`reference`) dotted.
#'
#' @param fit An `ouroboros_eos` from [eos_fit()].
#' @param lattice Optional function turning the volume per cell into a
#'   lattice constant for the x axis, e.g. `function(V) (4 * V)^(1/3)` for the
#'   primitive cell of an fcc lattice (the edge of the conventional cube).
#' @param reference Optional experimental value on the x axis (volume per
#'   atom, or the lattice constant with `lattice`).
#' @param color Colour of the points and the curve.
#' @param interactive Return an interactive 'plotly' version; default
#'   `getOption("Ouroboros.interactive", FALSE)`.
#' @return A ggplot object (or a plotly object with `interactive = TRUE`).
#' @seealso [eos_fit()].
#' @export
plot_eos <- function(fit, lattice = NULL, reference = NULL, color = "#2166AC",
                     interactive = getOption("Ouroboros.interactive", FALSE)) {
  .need_ggplot2()
  conv <- if (is.null(lattice)) function(V) V / fit$atoms else lattice
  vr <- range(fit$data$volume)
  V <- seq(vr[1], vr[2], length.out = 200)
  mev <- 27211.386246 / fit$atoms
  curve <- data.frame(x = conv(V), y = (stats::predict(fit, V) - fit$E0) * mev)
  pts <- data.frame(x = conv(fit$data$volume), y = (fit$data$energy - fit$E0) * mev)
  pts$text <- sprintf("x = %.4f<br>E \u2212 E0 = %.2f meV/atom", pts$x, pts$y)
  x0 <- conv(fit$V0)
  xlab <- if (is.null(lattice)) "volume per atom (\u00c5\u00b3)" else "lattice constant (\u00c5)"
  p <- ggplot2::ggplot(pts, ggplot2::aes(.data$x, .data$y, text = .data$text)) +
    ggplot2::geom_vline(xintercept = x0, linetype = "dashed", colour = "grey40") +
    ggplot2::geom_line(data = curve, ggplot2::aes(.data$x, .data$y), inherit.aes = FALSE,
                       colour = color, linewidth = 0.6) +
    ggplot2::geom_point(colour = color, size = 2) +
    ggplot2::labs(x = xlab, y = "E \u2212 E0 (meV/atom)") +
    ggplot2::theme_bw()
  if (!is.null(reference)) {
    p <- p + ggplot2::geom_vline(xintercept = reference, linetype = "dotted", colour = "#B2182B")
  }
  .interactive_plot(p, interactive)
}

#' Electron density of a periodic calculation as a cube
#'
#' The electron density of a converged PySCF k-point calculation on the
#' cell's uniform grid (`mf$get_rho()`), as an `ouroboros_cube` that covers
#' the whole cell (the grid is closed periodically, so isosurfaces reach the
#' cell faces) and can be drawn with [addCube()] on [NGLVieweR_crystal()].
#' With GTH pseudopotentials this is the **valence** density. With
#' `reference = "atoms"`, the superposition of spherical free-atom densities
#' (PySCF's atomic initial guess, `mf$get_init_guess(key = "atom")`) is
#' subtracted: the density that moves into the bonds.
#'
#' @param mf A converged PySCF k-point mean-field object (restricted).
#' @param reference `"none"` (the density) or `"atoms"` (the density minus
#'   the superposition of free-atom densities).
#' @details The grid sum times the voxel volume equals the number of
#'   electrons up to the resolution of the grid (exact for silicon with
#'   gth-dzvp; about 1 % off for coarse grids of minimal basis sets).
#' @return An `ouroboros_cube` (values in electrons per Bohr^3) whose
#'   `molecule` holds the atoms of the cell (with its `cell` attribute).
#' @seealso [addCube()], [NGLVieweR_crystal()], [pyscf_cell()].
#' @export
cell_density_cube <- function(mf, reference = c("none", "atoms")) {
  reference <- match.arg(reference)
  cell <- mf$cell
  mesh <- as.integer(cell$mesh)
  rho <- as.numeric(mf$get_rho())
  if (reference == "atoms") {
    rho <- rho - as.numeric(mf$get_rho(mf$get_init_guess(key = "atom")))
  }
  # PySCF's uniform grid: index (i, j, k) with k fastest (C order)
  d <- aperm(array(rho, rev(mesh)), c(3, 2, 1))
  # close the grid periodically: one more plane along each axis
  d <- d[c(seq_len(mesh[1]), 1), c(seq_len(mesh[2]), 1), c(seq_len(mesh[3]), 1), drop = FALSE]
  Lb <- matrix(cell$lattice_vectors(), 3, 3)          # Bohr, rows
  m <- as_molecule(cell)
  z <- match(m$symbol, .element_symbols)
  structure(list(comment = c(sprintf("Ouroboros: %s density of a periodic cell",
                                     if (reference == "atoms") "difference" else "valence"),
                             "OUTER LOOP: X, MIDDLE LOOP: Y, INNER LOOP: Z"),
                 origin = c(0, 0, 0), axes = Lb / mesh, n = mesh + 1L, data = d,
                 values = NULL, atomic_number = z,
                 nuclear_charge = vapply(seq_len(cell$natm) - 1L,
                                         function(i) as.numeric(cell$atom_charge(i)), 0),
                 molecule = m),
            class = "ouroboros_cube")
}
