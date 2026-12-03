#' Elastic network normal modes of a protein
#'
#' `anm_modes()` computes the normal modes of the anisotropic network model
#' (ANM): the Calpha atoms are joined by identical springs (force constant
#' `gamma`) when closer than `cutoff`, and the Hessian of this network is
#' diagonalised. The six zero modes (rotations and translations) are
#' dropped. The slowest modes describe the large, collective motions of a
#' protein (hinge and domain motions) and need seconds, not hours, of
#' computing time.
#'
#' The mean-square fluctuation of each Calpha atom, summed over all modes,
#' is proportional to its predicted B-factor; `anm_modes()` scales it to the
#' crystallographic B-factors by least squares and reports their correlation.
#' A correlation of about 0.5-0.7 is usual. It is lower when the structure
#' holds only part of an oligomer (residues at the missing interfaces seem too
#' free) or when its B-factors are poorly determined: for streptavidin, 3RY2
#' (two subunits, 0.95 A) gives r = 0.75 and 1STP (one subunit, 2.6 A) 0.16.
#' For AlphaFold models the B-factor column holds pLDDT, so the comparison
#' does not apply.
#'
#' Show a mode with [addNormalMode()], the fluctuations with
#' [plot_fluctuations()].
#'
#' @param x An `ouroboros_structure`, or a file path or text.
#' @param cutoff Spring cutoff distance (Angstrom); 15 is usual for the ANM.
#' @param gamma Spring force constant (arbitrary units; scales the
#'   eigenvalues only).
#' @param chains Chains to include (default all).
#' @param n_modes Number of slowest modes to keep.
#' @param altloc Passed to [structure_atoms()].
#' @return An `anm_modes` list: `eigenvalues` (`n_modes`, ascending),
#'   `modes` (array `[mode, residue, xyz]`, unit vectors), `residues` (data
#'   frame `chain`, `resno`, `icode`, `resname`, `x`, `y`, `z`, `b`, `msf`,
#'   `b_predicted`), `correlation` (Pearson, predicted vs crystallographic B),
#'   `cutoff`, `gamma`, and `structure` and `atoms` (without water; for the
#'   animation).
#' @references A. R. Atilgan, S. R. Durell, R. L. Jernigan, M. C. Demirel,
#'   O. Keskin and I. Bahar, Anisotropy of fluctuation dynamics of proteins
#'   with an elastic network model, Biophys. J. 80, 505 (2001).
#'   \doi{10.1016/S0006-3495(01)76033-X}
#' @examples
#' \dontrun{
#' sav <- rcsb_structure("3RY2")       # streptavidin with biotin
#' anm <- anm_modes(sav)
#' anm
#' plot_fluctuations(anm)
#' NGLVieweR_structure(sav, representation = NULL) |> addNormalMode(anm, mode = 1)
#' }
#' @export
anm_modes <- function(x, cutoff = 15, gamma = 1, chains = NULL, n_modes = 20,
                      altloc = "first") {
  if (!inherits(x, "ouroboros_structure")) x <- read_structure(x)
  atoms <- structure_atoms(x, altloc = altloc)
  if (!is.null(chains)) atoms <- atoms[atoms$chain %in% chains, , drop = FALSE]
  atoms <- atoms[!atoms$resname %in% c("HOH", "DOD", "WAT"), , drop = FALSE]
  ca <- .ca_atoms(atoms)
  n <- nrow(ca)
  if (n < 3) stop("anm_modes: fewer than 3 Calpha atoms.", call. = FALSE)
  if (n > 3000) {
    stop("anm_modes: ", n, " residues; the 3N x 3N Hessian would be too large for ",
         "this implementation. Choose chains with 'chains'.", call. = FALSE)
  }
  h <- .anm_hessian(as.matrix(ca[c("x", "y", "z")]), cutoff, gamma)
  e <- eigen(h, symmetric = TRUE)
  ord <- order(e$values)
  val <- e$values[ord]
  vec <- e$vectors[, ord, drop = FALSE]
  nz <- seq.int(7L, 3L * n)
  if (val[7] < 1e-6 * max(val)) {
    warning("anm_modes: more than six zero modes; the network is not connected ",
            "(increase 'cutoff').", call. = FALSE)
  }
  msf <- colSums(matrix(vec[, nz]^2 %*% (1 / val[nz]), nrow = 3))
  b <- ca$b
  ok <- is.finite(b) & b > 0
  scale <- if (sum(ok) > 2) sum(msf[ok] * b[ok]) / sum(msf[ok]^2) else NA_real_
  r <- if (sum(ok) > 2 && !identical(x$source, "AlphaFold DB")) {
    stats::cor(msf[ok], b[ok])
  } else NA_real_
  k <- nz[seq_len(min(n_modes, length(nz)))]
  modes <- aperm(array(vec[, k], dim = c(3, n, length(k))), c(3, 2, 1))
  res <- data.frame(ca[c("chain", "resno", "icode", "resname", "x", "y", "z", "b")],
                    msf = msf, b_predicted = msf * scale)
  structure(list(eigenvalues = val[k], modes = modes, residues = res, correlation = r,
                 cutoff = cutoff, gamma = gamma, structure = x, atoms = atoms),
            class = "anm_modes")
}

#' @export
print.anm_modes <- function(x, ...) {
  cat("<anm_modes> ", nrow(x$residues), " residues (chains ",
      paste(unique(x$residues$chain), collapse = ","), "), cutoff ", x$cutoff,
      " A, ", length(x$eigenvalues), " modes\n", sep = "")
  cat("  ", x$structure$source, " ", x$structure$id, "\n", sep = "")
  cat("  lowest eigenvalues: ", paste(signif(utils::head(x$eigenvalues, 5), 3), collapse = " "),
      "\n", sep = "")
  if (!is.na(x$correlation)) {
    cat(sprintf("  fluctuations vs crystallographic B-factors: r = %.2f\n", x$correlation))
  }
  invisible(x)
}

# ANM Hessian, vectorised: off-diagonal 3 x 3 blocks -gamma d d^T / r^2
.anm_hessian <- function(xyz, cutoff, gamma) {
  n <- nrow(xyz)
  d <- lapply(1:3, function(a) outer(xyz[, a], xyz[, a], "-"))
  r2 <- d[[1]]^2 + d[[2]]^2 + d[[3]]^2
  cn <- (r2 < cutoff^2) & (r2 > 0)
  r2[!cn] <- 1
  h <- matrix(0, 3 * n, 3 * n)
  for (a in 1:3) for (b in 1:3) {
    blk <- -gamma * d[[a]] * d[[b]] / r2 * cn
    diag(blk) <- -rowSums(blk)
    h[seq(a, 3 * n, 3), seq(b, 3 * n, 3)] <- blk
  }
  h
}

# Frames of a whole structure moving along one ANM mode: every atom follows
# the Calpha of its residue (other atoms, e.g. ligands, the nearest Calpha).
.anm_frames <- function(anm, mode, amplitude, nframes) {
  a <- anm$atoms
  res <- anm$residues
  v <- anm$modes[mode, , ]
  v <- v / max(sqrt(rowSums(v^2))) * amplitude
  key_a <- paste(a$chain, a$resno, a$icode)
  idx <- match(key_a, paste(res$chain, res$resno, res$icode))
  miss <- which(is.na(idx))
  if (length(miss)) {
    ca <- as.matrix(res[c("x", "y", "z")])
    idx[miss] <- vapply(miss, function(i) {
      which.min(colSums((t(ca) - c(a$x[i], a$y[i], a$z[i]))^2))
    }, 1L)
  }
  xyz <- as.matrix(a[c("x", "y", "z")])
  disp <- v[idx, , drop = FALSE]
  lapply(seq_len(nframes) - 1L, function(k) xyz + sin(2 * pi * k / nframes) * disp)
}

.add_anm_mode <- function(NGLVieweR, anm, mode, amplitude, nframes, representation = "cartoon",
                          color = NULL, param = list(), ligands = TRUE, ...) {
  if (mode < 1 || mode > length(anm$eigenvalues)) {
    stop("'mode' must be from 1 to ", length(anm$eigenvalues), ".", call. = FALSE)
  }
  frames <- .anm_frames(anm, mode, amplitude, nframes)
  reps <- list(list(type = representation, param = utils::modifyList(
    c(list(sele = "polymer"), .structure_colour(color, anm$structure$source)), param)))
  if (ligands) {
    reps <- c(reps, list(list(type = "ball+stick", param = list(sele = "ligand",
                                                                 colorScheme = "element"))))
  }
  dots <- list(...)
  player <- list(step = 1L, timeout = dots$timeout %||% 50,
                 interpolateType = dots$interpolateType %||% "",
                 interpolateStep = as.integer(dots$interpolateStep %||% 5),
                 mode = dots$mode %||% "loop", direction = dots$direction %||% "forward")
  w <- .add_action(NGLVieweR, list(
    type = "trajectory", name = dots$name %||% sprintf("ANM mode %d", mode), ext = "pdb",
    data = .pdb_text(anm$atoms, frames), representations = reps, player = player,
    play = !isFALSE(dots$play), nframes = nframes))
  attr(w, "eigenvalue") <- anm$eigenvalues[mode]
  w
}

#' Plot Calpha fluctuations
#'
#' Plots the predicted fluctuations of an [anm_modes()] result (scaled to
#' B-factors) and the crystallographic B-factors along the sequence, one
#' panel per chain.
#'
#' @param x An `anm_modes` result.
#' @return A ggplot.
#' @export
plot_fluctuations <- function(x) {
  .need_ggplot2()
  r <- x$residues
  d <- data.frame(chain = paste("chain", r$chain), resno = r$resno,
                  value = c(r$b, r$b_predicted),
                  quantity = rep(c("crystallographic B", "ANM prediction (scaled)"),
                                 each = nrow(r)))
  if (identical(x$structure$source, "AlphaFold DB") || all(!is.finite(r$b_predicted))) {
    d <- d[d$quantity != "crystallographic B", ]
    d$value[] <- r$msf
    d$quantity <- "ANM mean-square fluctuation"
  }
  ggplot2::ggplot(d, ggplot2::aes(.data$resno, .data$value, colour = .data$quantity)) +
    ggplot2::geom_line() +
    ggplot2::facet_wrap(~chain, ncol = 1, scales = "free_x") +
    ggplot2::labs(x = "residue number", y = expression(B ~ (ring(A)^2)), colour = NULL,
                  subtitle = if (!is.na(x$correlation)) sprintf("r = %.2f", x$correlation)) +
    ggplot2::theme_minimal() + ggplot2::theme(legend.position = "bottom")
}
