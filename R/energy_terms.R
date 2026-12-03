# Energy decomposition of HF and Kohn-Sham results, and its plot

# Exchange and correlation parts of hybrid functionals that libxc stores as
# one functional (PySCF/libxc names; the exact-exchange fraction is added
# separately). Pure functionals are split automatically from their libxc
# components.
.xc_hybrid_parts <- list(
  HYB_GGA_XC_B3LYP = c(x = "0.08*LDA_X + 0.72*GGA_X_B88,",
                       c = ",0.19*LDA_C_VWN_RPA + 0.81*GGA_C_LYP"),
  HYB_GGA_XC_PBEH  = c(x = "0.75*GGA_X_PBE,", c = ",GGA_C_PBE"),
  HYB_GGA_XC_B3PW91 = c(x = "0.08*LDA_X + 0.72*GGA_X_B88,",
                        c = ",0.19*LDA_C_PW + 0.81*GGA_C_PW91")
)

# libxc name of a functional id (as PySCF's XC_CODES knows it)
.libxc_name <- function(id, codes) {
  keys <- names(codes)[vapply(codes, function(v) is.numeric(v) && length(v) == 1 &&
                                v == id, NA)]
  keys <- grep("^(HYB_)?(LDA|GGA|MGGA)_(X|C|XC|K)(_|$)", keys, value = TRUE)
  if (length(keys)) keys[1] else NA_character_
}

# Split an xc code into exchange-only and correlation-only codes, or NULL
.xc_split <- function(xc) {
  libxc <- RPySCF::pyscf_import("dft")$libxc
  parsed <- reticulate::py_to_r(libxc$parse_xc(xc))
  facs <- parsed[[2]]
  codes <- reticulate::py_to_r(libxc$XC_CODES)
  x <- character(0); cc <- character(0)
  for (f in facs) {
    id <- as.integer(f[[1]]); fac <- as.numeric(f[[2]])
    nm <- .libxc_name(id, codes)
    if (is.na(nm)) return(NULL)
    if (grepl("_XC_", nm)) {
      parts <- .xc_hybrid_parts[[nm]]
      if (is.null(parts) || fac != 1) return(NULL)
      x <- c(x, sub(",$", "", parts[["x"]])); cc <- c(cc, sub("^,", "", parts[["c"]]))
    } else if (grepl("_X(_|$)", nm)) {
      x <- c(x, sprintf("%.12g*%s", fac, nm))
    } else if (grepl("_C_", nm)) {
      cc <- c(cc, sprintf("%.12g*%s", fac, nm))
    } else {
      return(NULL)
    }
  }
  c(x = if (length(x)) paste0(paste(x, collapse = " + "), ",") else NA_character_,
    c = if (length(cc)) paste0(",", paste(cc, collapse = " + ")) else NA_character_)
}

.method_name <- function(mf) {
  if (reticulate::py_has_attr(mf, "xc")) toupper(mf$xc) else "HF"
}

#' Energy terms of HF and Kohn-Sham results
#'
#' Splits the total energy of converged PySCF HF or Kohn-Sham (DFT) results
#' into the terms of the energy expression,
#' \eqn{E = T + V_{ne} + J + E_{xc} + E_{nuc}}: kinetic energy, nuclear
#' attraction, Coulomb repulsion, exchange-correlation and nuclear repulsion.
#' For HF, \eqn{E_{xc}} is the exact (HF) exchange. For Kohn-Sham results it
#' is split into the exact-exchange part of a hybrid (\eqn{a E_x^{HF}}), the
#' density-functional exchange and the correlation, each integrated on the
#' calculation's own grid.
#'
#' Pure functionals are split from their libxc components; the hybrids
#' B3LYP (PySCF's `"b3lyp"`, VWN-RPA), PBE0 and B3PW91 from built-in
#' definitions. For other functionals (e.g. range-separated hybrids) only
#' the sum \eqn{E_{xc}} is given and the split columns are `NA`.
#'
#' @param x A converged PySCF mean-field object (RHF, UHF, RKS, UKS, ...),
#'   or a named list of them (one row each).
#' @return A data frame with one row per result: `method`, `T`, `V_ne`, `J`,
#'   `E_x_HF` (exact-exchange contribution: all exchange for HF, the
#'   fraction \eqn{a} for hybrids, 0 for pure functionals), `E_x_DFT`,
#'   `E_c`, `E_xc` (their sum), `E_nuc`, `E_total` (PySCF's `e_tot`),
#'   `residual` (sum of the terms minus `E_total`, a check; `NA` when the
#'   functional could not be split) and `exact_exchange` (the full exact
#'   exchange energy of the orbitals), all in Hartree.
#' @seealso [plot_energy_decomposition()].
#' @examples
#' \dontrun{
#' mol <- RPySCF::pyscf_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
#'                        basis = "cc-pvdz", verbose = 0L)
#' hf <- RPySCF::scf_RHF(mol); hf$kernel()
#' ks <- RPySCF::dft_RKS(mol); ks$xc <- "pbe"; ks$kernel()
#' energy_decomposition(list(HF = hf, PBE = ks))
#' }
#' @export
energy_decomposition <- function(x) {
  runs <- if (is.list(x) && !inherits(x, "python.builtin.object")) x else list(x)
  if (is.null(names(runs))) names(runs) <- vapply(runs, .method_name, "")
  do.call(rbind, lapply(names(runs), function(k) .energy_terms(runs[[k]], k)))
}

.energy_terms <- function(mf, method) {
  mol <- mf$mol
  D <- mf$make_rdm1()
  unrestricted <- length(dim(D)) == 3
  Dt <- if (unrestricted) D[1, , ] + D[2, , ] else D
  K <- mf$get_k(dm = D)
  Ex_exact <- if (unrestricted) -0.5 * sum(D * K) else -0.25 * sum(D * K)
  T <- sum(Dt * mol$intor("int1e_kin"))
  V <- sum(Dt * mol$intor("int1e_nuc"))
  J <- 0.5 * sum(Dt * mf$get_j(dm = Dt))
  E_nuc <- mf$energy_nuc()
  E_tot <- mf$e_tot
  if (!reticulate::py_has_attr(mf, "xc")) {
    Ex_hf <- Ex_exact; Ex_dft <- 0; Ec <- 0; Exc <- Ex_exact
    resid <- T + V + J + Exc + E_nuc - E_tot
  } else {
    ni <- mf[["_numint"]]
    omega <- ni$rsh_coeff(mf$xc)[[1]]
    a <- ni$hybrid_coeff(mf$xc)
    split <- if (omega == 0) .xc_split(mf$xc) else NULL
    eval_xc <- function(code) {
      if (is.na(code)) return(0)
      if (unrestricted) ni$nr_uks(mol, mf$grids, code, D)[[2]]
      else ni$nr_rks(mol, mf$grids, code, D)[[2]]
    }
    if (is.null(split)) {
      Ex_hf <- NA_real_; Ex_dft <- NA_real_; Ec <- NA_real_
      Exc <- E_tot - T - V - J - E_nuc
      resid <- NA_real_
    } else {
      Ex_hf <- a * Ex_exact
      Ex_dft <- eval_xc(split[["x"]])
      Ec <- eval_xc(split[["c"]])
      Exc <- Ex_hf + Ex_dft + Ec
      resid <- T + V + J + Exc + E_nuc - E_tot
    }
  }
  data.frame(method = method, T = T, V_ne = V, J = J, E_x_HF = Ex_hf,
             E_x_DFT = Ex_dft, E_c = Ec, E_xc = Exc, E_nuc = E_nuc,
             E_total = E_tot, residual = resid, exact_exchange = Ex_exact,
             stringsAsFactors = FALSE)
}

#' Plot the energy terms of several methods
#'
#' Grouped bars of the terms of [energy_decomposition()]. With a reference
#' method (by default the first row, e.g. HF) the bars are the changes of
#' each term relative to it, which shows where the methods differ: the large
#' terms \eqn{T}, \eqn{V_{ne}} and \eqn{J} nearly cancel and the difference
#' comes from exchange and correlation.
#'
#' @param x An [energy_decomposition()] data frame, or what it accepts.
#' @param reference Row (number or method name) to subtract, or `NULL` for
#'   the absolute terms.
#' @param split_xc Show exchange and correlation as separate bars instead of
#'   their sum.
#' @param unit `"mEh"` or `"Eh"`.
#' @param colors Optional named vector of colours per method.
#' @param interactive Return an interactive 'plotly' version with hover
#'   texts; default `getOption("Ouroboros.interactive", FALSE)`.
#' @return A ggplot object (or a plotly object with `interactive = TRUE`).
#' @seealso [energy_decomposition()], [plot_method_comparison()].
#' @examples
#' terms <- data.frame(method = c("HF", "PBE"), T = c(76.0036, 76.0271),
#'   V_ne = c(-199.1133, -199.1394), J = c(46.8215, 46.8069),
#'   E_x_HF = c(-8.9584, 0), E_x_DFT = c(0, -8.9301), E_c = c(0, -0.3269),
#'   E_xc = c(-8.9584, -9.2570), E_nuc = 9.1895, E_total = c(-76.0571, -76.3728))
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot_energy_decomposition(terms)
#' @export
plot_energy_decomposition <- function(x, reference = 1L, split_xc = FALSE,
                                      unit = c("mEh", "Eh"), colors = NULL,
                                      interactive = getOption("Ouroboros.interactive", FALSE)) {
  .need_ggplot2()
  unit <- match.arg(unit)
  d <- if (is.data.frame(x)) x else energy_decomposition(x)
  d$E_x <- d$E_x_HF + d$E_x_DFT
  terms <- if (split_xc) c(T = "T", V_ne = "V_ne", J = "J", E_x = "exchange",
                           E_c = "correlation", E_total = "total")
           else c(T = "T", V_ne = "V_ne", J = "J", E_xc = "exchange-correlation",
                  E_total = "total")
  if (is.null(reference)) terms <- c(terms[-length(terms)], E_nuc = "E_nuc", terms[length(terms)])
  scale <- if (unit == "mEh") 1000 else 1
  ref <- NULL
  if (!is.null(reference)) {
    ref <- if (is.character(reference)) match(reference, d$method) else as.integer(reference)
    if (is.na(ref) || ref < 1 || ref > nrow(d)) stop("reference not found in x.", call. = FALSE)
  }
  rows <- setdiff(seq_len(nrow(d)), ref)
  long <- do.call(rbind, lapply(rows, function(i) {
    v <- unlist(d[i, names(terms)])
    if (!is.null(ref)) v <- v - unlist(d[ref, names(terms)])
    data.frame(method = d$method[i], term = unname(terms), value = scale * unname(v),
               stringsAsFactors = FALSE)
  }))
  long$term <- factor(long$term, levels = unname(terms))
  long$method <- factor(long$method, levels = d$method[rows])
  long$text <- sprintf("%s, %s<br>%s%s %s", long$method, long$term,
                       if (is.null(ref)) "" else "\u0394 = ",
                       formatC(long$value, format = "f", digits = if (unit == "mEh") 1 else 6,
                               flag = if (is.null(ref)) "" else "+"), unit)
  ylab <- if (is.null(ref)) sprintf("energy (%s)", unit)
          else sprintf("E(method) - E(%s) (%s)", d$method[ref], unit)
  p <- suppressWarnings(
    ggplot2::ggplot(long, ggplot2::aes(.data$term, .data$value, fill = .data$method,
                                       text = .data$text)) +
      ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.75)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
    ggplot2::labs(x = NULL, y = ylab, fill = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "bottom", panel.grid.major.x = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank())
  if (!is.null(colors)) p <- p + ggplot2::scale_fill_manual(values = colors)
  .interactive_plot(p, interactive)
}
