# All 30 vibrations of benzene (3N - 6 for N = 12), RHF/6-31G*: an animated
# gallery with the displacement arrows, the symmetry species of every mode,
# its infrared intensity and Raman activity, and the IR and Raman spectra.
#
#   demo("benzene_modes", package = "Ouroboros")
#
# Writes benzene_modes.html, benzene_modes.csv and benzene_spectra.png to
# R's temporary directory (tempdir()) and opens the page in the browser.
#
# The D6h geometry has only two parameters (r(CC) and r(CH)), so it is
# optimised directly in those two, which keeps the symmetry exact; a general
# optimiser leaves errors of about 1e-6 Angstrom that break the point-group
# detection. Then PySCF's analytic Hessian and
# pyscf.hessian.thermo.harmonic_analysis (integer isotope masses, H = 1,
# C = 12).
#
# Each mode is classified by its D6h symmetry species: every symmetry
# operation is applied to the normal mode (rotation of the displacements
# plus the permutation of the atoms it causes), the character is the trace
# over the degenerate set, and the characters are matched to the character
# table. The result must be the textbook decomposition
# Gamma(vib) = 2 a1g + a2g + 2 b2g + e1g + 4 e2g + a2u + 2 b1u + 2 b2u
#              + 3 e1u + 2 e2u,
# which the script checks. Infrared activity then follows from the dipole
# (a2u for z, e1u for x and y) and Raman activity from the polarisability
# (a1g, e1g, e2g); the other 15 modes are silent in both.
#
# The intensities are computed independently of these labels, by
# vibrational_intensities(): dipole and polarisability derivatives along
# each normal coordinate by central differences (+-0.01 A amu^1/2), the
# polarisability from CPHF at each geometry (60 SCF + 60 CPHF). Exactly the
# modes the species allow come out non-zero, which the script checks.
#
#   benzene_modes.html  gallery, spectra (interactive) and table
#   benzene_modes.csv   the table
#   benzene_spectra.png IR and Raman spectra (static)
#
# Run time about 75 s (optimisation 15 s, Hessian 17 s, intensities 35 s).

suppressMessages({
  library(Ouroboros)
  library(RPySCF)
  library(htmltools)
  library(ggplot2)
})
out <- tempdir()
dir.create(out, showWarnings = FALSE, recursive = TRUE)
t0 <- Sys.time()
tick <- function(...) cat(sprintf("[%4.0f s] ", as.numeric(Sys.time() - t0, units = "secs")),
                          ..., "\n", sep = "")

# ---- 1. exact D6h geometry, optimised in r(CC) and r(CH) --------------------
ang <- (0:5) * pi / 3
geometry <- function(p) {
  molecule(rep(c("C", "H"), each = 6),
           x = c(p[1] * cos(ang), p[2] * cos(ang)), y = c(p[1] * sin(ang), p[2] * sin(ang)),
           z = 0, title = "benzene")
}
scf <- function(m) {
  mol <- gto_M(atom = as_atom(m), basis = "6-31g*", cart = TRUE, verbose = 0L)
  mf <- scf_RHF(mol)
  mf$kernel()
  mf
}
opt <- stats::optim(c(1.39, 2.48), function(p) as.numeric(scf(geometry(p))$e_tot),
                    method = "Nelder-Mead", control = list(reltol = 1e-12))
bz <- guess_bonds(geometry(opt$par))
mf <- scf(bz)
tick(sprintf("RHF/6-31G* (Cartesian d): r(CC) %.5f, r(CH) %.5f A, E = %.8f Eh",
             opt$par[1], opt$par[2] - opt$par[1], opt$value))

# ---- 2. Hessian and harmonic analysis ---------------------------------------
freqs <- harmonic_analysis(mf, hess = mf$Hessian()$kernel())
nu <- freqs$freq_wavenumber
nm <- freqs$norm_mode                      # mode x atom x xyz, Cartesian
o <- order(nu)
nu <- nu[o]
nm <- nm[o, , , drop = FALSE]
tick(sprintf("%d modes, %.0f .. %.0f cm^-1", length(nu), min(nu), max(nu)))

# ---- 3. symmetry species ------------------------------------------------------
# classes of D6h in the order used by the character table below
rot_z <- function(a) matrix(c(cos(a), sin(a), 0, -sin(a), cos(a), 0, 0, 0, 1), 3)
c2_axis <- function(a) matrix(c(cos(2 * a), sin(2 * a), 0, sin(2 * a), -cos(2 * a), 0,
                                0, 0, -1), 3)             # C2 about an in-plane axis
sigma_v <- function(a) matrix(c(cos(2 * a), sin(2 * a), 0, sin(2 * a), -cos(2 * a), 0,
                                0, 0, 1), 3)              # mirror containing z
sh <- diag(c(1, 1, -1))
CLASSES <- list(
  E = list(diag(3)),
  "2C6" = list(rot_z(pi / 3), rot_z(-pi / 3)),
  "2C3" = list(rot_z(2 * pi / 3), rot_z(-2 * pi / 3)),
  C2 = list(rot_z(pi)),
  "3C2'" = lapply(c(0, 1, 2) * pi / 3, c2_axis),              # through the C-H bonds
  "3C2''" = lapply(c(0, 1, 2) * pi / 3 + pi / 6, c2_axis),    # through the C-C bonds
  i = list(-diag(3)),
  "2S3" = list(sh %*% rot_z(2 * pi / 3), sh %*% rot_z(-2 * pi / 3)),
  "2S6" = list(sh %*% rot_z(pi / 3), sh %*% rot_z(-pi / 3)),
  "sh" = list(sh),
  "3sd" = lapply(c(0, 1, 2) * pi / 3 + pi / 6, sigma_v),      # planes through C-C bonds
  "3sv" = lapply(c(0, 1, 2) * pi / 3, sigma_v))               # planes through C-H bonds
TABLE <- rbind(
  a1g = c(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1),
  a2g = c(1, 1, 1, 1, -1, -1, 1, 1, 1, 1, -1, -1),
  b1g = c(1, -1, 1, -1, 1, -1, 1, -1, 1, -1, 1, -1),
  b2g = c(1, -1, 1, -1, -1, 1, 1, -1, 1, -1, -1, 1),
  e1g = c(2, 1, -1, -2, 0, 0, 2, 1, -1, -2, 0, 0),
  e2g = c(2, -1, -1, 2, 0, 0, 2, -1, -1, 2, 0, 0),
  a1u = c(1, 1, 1, 1, 1, 1, -1, -1, -1, -1, -1, -1),
  a2u = c(1, 1, 1, 1, -1, -1, -1, -1, -1, -1, 1, 1),
  b1u = c(1, -1, 1, -1, 1, -1, -1, 1, -1, 1, -1, 1),
  b2u = c(1, -1, 1, -1, -1, 1, -1, 1, -1, 1, 1, -1),
  e1u = c(2, 1, -1, -2, 0, 0, -2, -1, 1, 2, 0, 0),
  e2u = c(2, -1, -1, 2, 0, 0, -2, 1, 1, -2, 0, 0))
colnames(TABLE) <- names(CLASSES)

X <- as.matrix(bz[c("x", "y", "z")])
mass <- ifelse(bz$symbol == "C", 12, 1)            # as in the harmonic analysis
permutation <- function(R) {
  Y <- X %*% t(R)
  p <- apply(Y, 1, function(q) which.min(colSums((t(X) - q)^2)))
  stopifnot(identical(sort(p), seq_len(nrow(X))),
            max(abs(Y - X[p, ])) < 1e-6)           # exact symmetry operation
  p
}
perms <- lapply(CLASSES, function(cl) lapply(cl, permutation))
# degenerate sets (frequencies equal to 1 cm^-1)
set <- cumsum(c(1, diff(nu) > 1))
irrep <- character(length(nu))
chars <- matrix(NA_real_, length(unique(set)), length(CLASSES),
                dimnames = list(NULL, names(CLASSES)))
for (g in unique(set)) {
  idx <- which(set == g)
  D <- lapply(idx, function(k) nm[k, , ])
  # orthonormal basis of the set in the mass-weighted metric
  M <- do.call(cbind, lapply(D, function(d) as.vector(sqrt(mass) * d)))
  M <- qr.Q(qr(M))
  for (cn in names(CLASSES)) {
    ch <- vapply(seq_along(CLASSES[[cn]]), function(j) {
      R <- CLASSES[[cn]][[j]]; p <- perms[[cn]][[j]]
      T <- apply(M, 2, function(col) {
        d <- matrix(col, ncol = 3) %*% t(R)        # rotate the displacements
        as.vector(d[order(p), ])                   # and move them to the new atoms
      })
      sum(diag(crossprod(M, T)))
    }, numeric(1))
    chars[g, cn] <- mean(ch)                       # the class average = the character
  }
  hit <- which(apply(TABLE, 1, function(r) max(abs(r - chars[g, ])) < 0.05))
  irrep[idx] <- if (length(hit) == 1) rownames(TABLE)[hit] else "?"
}
tab <- data.frame(mode = seq_along(nu), wavenumber = round(nu, 1), symmetry = irrep,
                  degeneracy = as.integer(table(set)[set]))
tab$infrared <- tab$symmetry %in% c("a2u", "e1u")
tab$raman <- tab$symmetry %in% c("a1g", "e1g", "e2g")
counts <- table(irrep[!duplicated(set)])
expected <- c(a1g = 2, a2g = 1, b2g = 2, e1g = 1, e2g = 4, a2u = 1, b1u = 2, b2u = 2,
              e1u = 3, e2u = 2)
ok <- setequal(names(counts), names(expected)) &&
  all(as.integer(counts[names(expected)]) == expected)
tick("symmetry species: ", paste(names(counts), counts, sep = " x ", collapse = ", "),
     if (ok) "  (= the textbook decomposition)" else "  (DOES NOT match the textbook one)")
stopifnot(ok, !any(irrep == "?"))

# ---- 4. infrared intensities and Raman activities -----------------------------
modes <- list(freq_wavenumber = nu, norm_mode = nm)       # sorted as tab
ints <- vibrational_intensities(mf, modes, step = 0.01)
tab$ir_intensity <- signif(ints$ir_intensity, 4)            # km/mol
tab$raman_activity <- signif(ints$raman_activity, 4)        # A^4/amu
tab$depolarization <- round(ints$depolarization, 3)
# the selection rules from the species against the computed numbers
ir_on <- ints$ir_intensity > 1e-3
raman_on <- ints$raman_activity > 1e-3
stopifnot(identical(ir_on, tab$infrared), identical(raman_on, tab$raman))
tick(sprintf("intensities: IR non-zero for %d modes, Raman for %d (= the selection rules); ",
             sum(ir_on), sum(raman_on)),
     sprintf("largest inactive value %.1e km/mol, %.1e A^4/amu",
             max(ints$ir_intensity[!ir_on]), max(ints$raman_activity[!raman_on])))
write.csv(tab, file.path(out, "benzene_modes.csv"), row.names = FALSE)

# ---- 5. spectra -------------------------------------------------------------
GREEK <- c(a1g = "a<sub>1g</sub>", a2g = "a<sub>2g</sub>", b1g = "b<sub>1g</sub>",
           b2g = "b<sub>2g</sub>", e1g = "e<sub>1g</sub>", e2g = "e<sub>2g</sub>",
           a1u = "a<sub>1u</sub>", a2u = "a<sub>2u</sub>", b1u = "b<sub>1u</sub>",
           b2u = "b<sub>2u</sub>", e1u = "e<sub>1u</sub>", e2u = "e<sub>2u</sub>")
st <- data.frame(mode = tab$mode, wavenumber = nu, symmetry = tab$symmetry,
                 ir_intensity = ints$ir_intensity, raman_activity = ints$raman_activity)
spectra <- list(IR = vib_spectrum(st, "IR", fwhm = 15),
                Raman = vib_spectrum(st, "Raman", fwhm = 15))
ggsave(file.path(out, "benzene_spectra.png"),
       plot_vib_spectrum(spectra) +
         labs(title = "Benzene RHF/6-31G*: harmonic IR and Raman spectra",
              subtitle = "Lorentzians, FWHM 15 cm\u207b\u00b9; unscaled harmonic wavenumbers"),
       width = 7, height = 5.5, dpi = 150, bg = "white")
spectra_widget <- plot_vib_spectrum(spectra, interactive = TRUE)

# ---- 6. gallery of all 30 modes ----------------------------------------------
captions <- sprintf("%s%s%s", GREEK[tab$symmetry],
                    ifelse(tab$degeneracy > 1, " (degenerate)", ""),
                    ifelse(tab$infrared, sprintf(", IR %.3g km/mol", tab$ir_intensity),
                           ifelse(tab$raman, sprintf(", Raman %.3g &Aring;<sup>4</sup>/amu",
                                                     tab$raman_activity), ", silent")))
g <- normal_mode_gallery(bz, modes, captions = captions, ncol = 6)

# ---- 7. page with the table ----------------------------------------------------
num <- function(v, on) if (on) sprintf("%.3g", v) else "\u2013"
row_html <- function(i) {
  tags$tr(tags$td(tab$mode[i]), tags$td(sprintf("%.0f", tab$wavenumber[i])),
          tags$td(HTML(GREEK[[tab$symmetry[i]]])),
          tags$td(if (tab$degeneracy[i] > 1) "2" else "1"),
          tags$td(if (tab$infrared[i]) "IR" else if (tab$raman[i]) "Raman" else "\u2013"),
          tags$td(num(tab$ir_intensity[i], tab$infrared[i]), style = "text-align: right;"),
          tags$td(num(tab$raman_activity[i], tab$raman[i]), style = "text-align: right;"),
          tags$td(if (tab$raman[i]) sprintf("%.2f", tab$depolarization[i]) else "\u2013",
                  style = "text-align: right;"))
}
tbl <- tags$table(
  style = "border-collapse: collapse; font-size: 90%;",
  tags$thead(tags$tr(lapply(c("mode", "cm\u207b\u00b9", "species", "degeneracy", "active",
                              "IR (km/mol)", "Raman (\u00c5\u2074/amu)", "depolarisation"),
                            function(h) tags$th(h, style = "padding: 2px 10px;")))),
  tags$tbody(lapply(seq_len(nrow(tab)), row_html)))
doc <- tagList(
  div(style = "font-family: sans-serif; max-width: 1200px; margin: auto;",
      tags$h2("Benzene: all 30 normal modes (RHF/6-31G*)"),
      tags$p(HTML(paste0(
        "Harmonic frequencies at the optimised D<sub>6h</sub> geometry (r(CC) ",
        sprintf("%.4f", opt$par[1]), " &Aring;, r(CH) ", sprintf("%.4f", opt$par[2] - opt$par[1]),
        " &Aring;, E = ", sprintf("%.6f", opt$value), " E<sub>h</sub>), with integer isotope ",
        "masses. Harmonic RHF frequencies are about 10 % above the observed fundamentals. ",
        "The symmetry species are computed from the modes themselves; they give ",
        "&Gamma;<sub>vib</sub> = 2a<sub>1g</sub> + a<sub>2g</sub> + 2b<sub>2g</sub> + ",
        "e<sub>1g</sub> + 4e<sub>2g</sub> + a<sub>2u</sub> + 2b<sub>1u</sub> + ",
        "2b<sub>2u</sub> + 3e<sub>1u</sub> + 2e<sub>2u</sub>. Only a<sub>2u</sub> and ",
        "e<sub>1u</sub> are infrared active and a<sub>1g</sub>, e<sub>1g</sub>, ",
        "e<sub>2g</sub> Raman active; the other 15 modes are silent in both."))),
      tags$p(HTML(paste0(
        "The intensities are computed separately, from the derivatives of the dipole ",
        "moment and of the (CPHF) polarisability along each normal coordinate, and ",
        "they reproduce these rules: the silent modes come out at numerical zero. ",
        "For a degenerate pair the intensity of the pair is the sum of the two values. ",
        "The depolarisation ratio is 3/4 for all Raman modes except the two totally ",
        "symmetric a<sub>1g</sub> ones."))),
      g, tags$h3("Spectra"), spectra_widget, tags$h3("Modes"), tbl))
html <- save_html_page(doc, file.path(out, "benzene_modes.html"),
                       title = "Benzene: all 30 vibrations")
tick(sprintf("wrote %s (%.1f MB), benzene_modes.csv and benzene_spectra.png", basename(html),
             file.size(html) / 1e6))
if (interactive()) utils::browseURL(html)
