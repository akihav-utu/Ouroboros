#' Ligand-residue interaction energies
#'
#' `interaction_energies()` computes, for each residue of a [binding_site()]
#' result, the interaction energy with the ligand:
#' \deqn{E_{int} = E(LR) - E(L) - E(R)}
#' from DFT (or HF) with PySCF ('RPySCF'), on the fragments of
#' [site_fragments()] (each capped with hydrogens, with the site's
#' hydrogens). With `counterpoise = TRUE` the monomers are computed in the
#' basis of the pair (ghost atoms; Boys-Bernardi), which removes the basis set
#' superposition error. Dispersion, which DFT misses and which dominates
#' stacking (e.g. with Trp), is added as D4 (Python package `dftd4`); it
#' needs no counterpoise correction.
#'
#' The energies are gas-phase values: between charged fragments (an Asp and
#' a carboxylate ligand) they are dominated by the unscreened Coulomb
#' interaction. `eps` screens them with a polarisable continuum (PCM) of that
#' dielectric constant (about 4 for a protein interior). The values are a
#' pairwise picture: cooperativity, desolvation and entropy are not included.
#'
#' Computing time grows quickly with size: three SCF runs per residue (two
#' without counterpoise). On a laptop (8 threads) one biotin-Asp pair (45
#' atoms) at B3LYP/def2-SVP with density fitting took about 2 minutes, so all
#' 16 residues of the biotin site take about half an hour. Start with a few
#' `residues`; the progress messages give an estimate of the time left.
#'
#' @param site A [binding_site()] result.
#' @param residues Residues to compute: names as in [site_fragments()]
#'   (`"ASP128:A"`), `"chain:resno"` strings or residue numbers; default all.
#' @param xc Exchange-correlation functional (PySCF name), or `"hf"`.
#' @param basis Basis set.
#' @param dispersion `"d4"` (the D4 correction for `xc`) or `"none"`.
#' @param counterpoise Counterpoise correction.
#' @param density_fit Density fitting (much faster; small error).
#' @param eps Dielectric constant for PCM screening, or `NULL` (gas phase).
#' @param conv_tol SCF convergence threshold (Hartree).
#' @param verbose Print progress.
#' @return A data frame, one row per residue: `residue`, `chain`, `resno`,
#'   `resname`, `distance` (minimum to the ligand, Angstrom), `charge`,
#'   `e_int` (kJ/mol, total), `e_scf` (the SCF part), `e_disp` (D4 part)
#'   and `seconds`. Attribute `method`.
#' @references S. F. Boys and F. Bernardi, The calculation of small molecular
#'   interactions by the differences of separate total energies. Some
#'   procedures with reduced errors, Mol. Phys. 19, 553 (1970).
#'   \doi{10.1080/00268977000101561}
#'
#'   E. Caldeweyher, S. Ehlert, A. Hansen, H. Neugebauer, S. Spicher, C.
#'   Bannwarth and S. Grimme, A generally applicable atomic-charge dependent
#'   London dispersion correction, J. Chem. Phys. 150, 154122 (2019).
#'   \doi{10.1063/1.5090222}
#' @examples
#' \dontrun{
#' sav <- rcsb_structure("3RY2")
#' site <- binding_site(sav, "BTN", cutoff = 4)
#' ie <- interaction_energies(site, residues = c("SER27:A", "TRP79:A"))
#' plot_interactions(ie)
#' NGLVieweR_structure(sav, color = "lightgrey") |> addBindingSite(site, values = ie)
#' }
#' @export
interaction_energies <- function(site, residues = NULL, xc = "b3lyp", basis = "def2-svp",
                                 dispersion = c("d4", "none"), counterpoise = TRUE,
                                 density_fit = TRUE, eps = NULL, conv_tol = 1e-9,
                                 verbose = TRUE) {
  dispersion <- match.arg(dispersion)
  .need_pyscf()
  if (dispersion == "d4") .need_python_module("dftd4", "dispersion = \"d4\"", "dftd4")
  fr <- site_fragments(site)
  lig <- fr$ligand
  rs <- fr[-1]
  if (!is.null(residues)) {
    tag <- vapply(rs, function(f) paste0(f$chain[1], ":", f$resno[1]), "")
    pick <- names(rs) %in% residues | tag %in% residues |
      (is.numeric(residues) & vapply(rs, function(f) f$resno[1], 0L) %in% residues)
    if (!any(pick)) stop("interaction_energies: none of 'residues' is in the site.", call. = FALSE)
    rs <- rs[pick]
  }
  info <- attr(site, "residues")
  run <- function(m, ghost = NULL) {
    if (!is.null(ghost)) m$ghost <- ghost
    q <- sum(m$formal_charge[!m$ghost])
    t0 <- Sys.time()
    e <- .scf_energy(m, q, xc, basis, density_fit, eps, conv_tol)
    attr(e, "seconds") <- as.numeric(Sys.time() - t0, units = "secs")
    e
  }
  h2kj <- 2625.4996
  e_l <- if (!counterpoise) run(lig)
  d_l <- if (dispersion == "d4") .d4_energy(lig, xc)
  out <- list()
  t_all <- Sys.time()
  for (k in seq_along(rs)) {
    r <- rs[[k]]
    t0 <- Sys.time()
    pair <- .combine_molecules(lig, r)
    n_l <- nrow(lig)
    in_l <- seq_len(nrow(pair)) <= n_l
    e_lr <- run(pair)
    if (counterpoise) {
      e_a <- run(pair, ghost = !in_l)
      e_b <- run(pair, ghost = in_l)
    } else {
      e_a <- e_l
      e_b <- run(r)
    }
    e_scf <- as.numeric(e_lr - e_a - e_b) * h2kj
    e_disp <- if (dispersion == "d4") (.d4_energy(pair, xc) - d_l - .d4_energy(r, xc)) * h2kj else 0
    sec <- as.numeric(Sys.time() - t0, units = "secs")
    row <- info[info$chain == r$chain[1] & info$resno == r$resno[1], , drop = FALSE]
    out[[k]] <- data.frame(residue = names(rs)[k], chain = r$chain[1], resno = r$resno[1],
                           resname = r$resname[1], distance = row$distance[1],
                           charge = attr(r, "charge"), e_int = e_scf + e_disp, e_scf = e_scf,
                           e_disp = e_disp, seconds = sec,
                           stringsAsFactors = FALSE)
    if (verbose) {
      el <- as.numeric(Sys.time() - t_all, units = "secs")
      left <- el / k * (length(rs) - k)
      message(sprintf("%-10s %8.1f kJ/mol  (%.0f s%s)", names(rs)[k], e_scf + e_disp, sec,
                      if (k < length(rs)) sprintf("; about %.0f min left", left / 60) else ""))
    }
  }
  res <- do.call(rbind, out)
  attr(res, "method") <- sprintf("%s%s/%s%s%s%s", toupper(xc),
                                 if (dispersion == "d4") "-D4" else "", basis,
                                 if (density_fit) " (density fitting)" else "",
                                 if (counterpoise) ", counterpoise" else "",
                                 if (!is.null(eps)) sprintf(", PCM eps = %g", eps) else "")
  res
}

#' Plot interaction energies
#'
#' Bar chart of an [interaction_energies()] result: the SCF and dispersion
#' parts stacked, the total as a point; attractive (negative) to the left.
#'
#' @param x An [interaction_energies()] result.
#' @return A ggplot.
#' @export
plot_interactions <- function(x) {
  .need_ggplot2()
  lev <- unique(x$residue[order(x$chain, x$resno)])
  d <- rbind(data.frame(residue = x$residue, part = "SCF (counterpoise)", value = x$e_scf),
             data.frame(residue = x$residue, part = "dispersion (D4)", value = x$e_disp))
  d$residue <- factor(d$residue, levels = rev(lev))
  tot <- data.frame(residue = factor(x$residue, levels = rev(lev)), value = x$e_int)
  ggplot2::ggplot(d, ggplot2::aes(.data$value, .data$residue)) +
    ggplot2::geom_col(ggplot2::aes(fill = .data$part), width = 0.7) +
    ggplot2::geom_point(data = tot, size = 2) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey40") +
    ggplot2::scale_fill_manual(values = c("SCF (counterpoise)" = "#4477AA",
                                          "dispersion (D4)" = "#CCBB44")) +
    ggplot2::labs(x = "interaction energy with the ligand (kJ/mol)", y = NULL, fill = NULL,
                  subtitle = attr(x, "method")) +
    ggplot2::theme_minimal() + ggplot2::theme(legend.position = "bottom")
}

# ---- internal ---------------------------------------------------------------

.need_pyscf <- function() {
  if (!requireNamespace("RPySCF", quietly = TRUE) || !isTRUE(RPySCF::pyscf_available())) {
    stop("this needs 'RPySCF' with a working PySCF.", call. = FALSE)
  }
  invisible(TRUE)
}

.combine_molecules <- function(a, b) {
  ba <- attr(a, "bonds"); bb <- attr(b, "bonds")
  bonds <- rbind(cbind(ba$from, ba$to, ba$order),
                 cbind(bb$from + nrow(a), bb$to + nrow(a), bb$order))
  m <- molecule(c(a$symbol, b$symbol), c(a$x, b$x), c(a$y, b$y), c(a$z, b$z),
                label = c(a$label, b$label), formal_charge = c(a$formal_charge, b$formal_charge),
                bonds = bonds, title = paste(attr(a, "title"), "+", attr(b, "title")))
  m
}

.scf_energy <- function(m, charge, xc, basis, density_fit, eps, conv_tol) {
  mol <- RPySCF::gto_M(atom = as_atom(m), basis = basis, charge = as.integer(charge),
                       spin = 0L, verbose = 0L)
  mf <- if (tolower(xc) == "hf") RPySCF::pyscf_import("scf")$RHF(mol) else {
    k <- RPySCF::pyscf_import("dft")$RKS(mol)
    k$xc <- xc
    k
  }
  if (density_fit) mf <- mf$density_fit()
  if (!is.null(eps)) {
    mf <- mf$PCM()
    mf$with_solvent$eps <- eps
  }
  mf$conv_tol <- conv_tol
  e <- mf$kernel()
  if (!isTRUE(mf$converged)) warning("SCF not converged for ", attr(m, "title"), call. = FALSE)
  as.numeric(e)
}

.d4_energy <- function(m, xc) {
  d4 <- reticulate::import("dftd4.interface", convert = TRUE)
  real <- !m$ghost
  z <- match(m$symbol[real], .element_symbols)
  pos <- as.matrix(m[real, c("x", "y", "z")]) / .BOHR
  model <- d4$DispersionModel(reticulate::np_array(as.integer(z)), reticulate::np_array(pos),
                              charge = as.numeric(sum(m$formal_charge[real])))
  res <- model$get_dispersion(d4$DampingParam(method = tolower(xc)), grad = FALSE)
  as.numeric(res$energy)
}
