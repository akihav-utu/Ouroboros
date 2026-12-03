#' Electron density at points, or on an integration grid
#'
#' The electron density (total, alpha, beta or spin) of a calculation at
#' arbitrary points, the counterpart of [mep_points()] for the density. Without
#' `points`, the density on a DFT integration grid of the molecule, with the
#' grid weights, so that integrals over space are sums:
#' `sum(g$weight * g$density)` is the number of electrons. Needs 'RPySCF'.
#'
#' @param mf A converged mean-field object (or a `Mole` with `dm`).
#' @param points Data frame with `x`, `y`, `z` (Angstrom), or a 3-column
#'   matrix; `NULL` for an integration grid.
#' @param dm Density matrix instead of `mf`'s (e.g. a correlated density in
#'   the AO basis); for `spin` other than `"total"`, alpha and beta
#'   matrices (an array 2 x n x n).
#' @param spin `"total"`, `"alpha"`, `"beta"` or `"spin"` (alpha minus beta).
#'   For a restricted closed-shell result, alpha and beta are each half the
#'   total density and the spin density is zero.
#' @param grid_level Level of the integration grid (PySCF's `grids.level`,
#'   0-9) when `points` is `NULL`.
#' @return With `points`: the density at the points (electrons/Bohr^3).
#'   Without: a data frame with `x`, `y`, `z` (Angstrom), `weight` (Bohr^3)
#'   and `density` (electrons/Bohr^3).
#' @seealso [mep_points()], [density_cube()].
#' @export
density_points <- function(mf, points = NULL, dm = NULL,
                           spin = c("total", "alpha", "beta", "spin"), grid_level = 5) {
  spin <- match.arg(spin)
  .need_rpyscf()
  mol <- .as_mole(mf)
  if (is.null(dm)) {
    if (.is_mole(mf)) stop("with a Mole, give 'dm'.", call. = FALSE)
    dm <- .make_rdm1(mf)
  }
  D <- if (length(dim(dm)) == 3) {
    switch(spin, total = dm[1, , ] + dm[2, , ], alpha = dm[1, , ], beta = dm[2, , ],
           spin = dm[1, , ] - dm[2, , ])
  } else {
    switch(spin, total = dm, alpha = dm / 2, beta = dm / 2, spin = 0 * dm)
  }
  numint <- reticulate::import("pyscf.dft.numint", convert = TRUE)
  rho_at <- function(coords) {           # coords in Bohr, in blocks
    out <- numeric(nrow(coords))
    for (p0 in seq(1, nrow(coords), by = 4000)) {
      i <- p0:min(nrow(coords), p0 + 3999)
      ao <- numint$eval_ao(mol, coords[i, , drop = FALSE])
      out[i] <- as.vector(numint$eval_rho(mol, ao, D))
    }
    out
  }
  if (!is.null(points)) {
    P <- if (is.data.frame(points)) as.matrix(points[c("x", "y", "z")]) else as.matrix(points)
    return(rho_at(P / .BOHR))
  }
  gen_grid <- reticulate::import("pyscf.dft.gen_grid", convert = TRUE)
  g <- gen_grid$Grids(mol)
  g$level <- as.integer(grid_level)
  invisible(g$build())
  xyz <- g$coords
  data.frame(x = xyz[, 1] * .BOHR, y = xyz[, 2] * .BOHR, z = xyz[, 3] * .BOHR,
             weight = as.vector(g$weights), density = rho_at(xyz))
}
