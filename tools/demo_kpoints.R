# k-point sampling of a periodic calculation: silicon (COD 9011998) in its
# primitive cell (2 atoms, primitive_cell()), PBE / GTH-PBE / gth-dzvp
# through pyscf_cell() and RPySCF, with n x n x n k-point meshes
# (cell$make_kpts(), Gamma-centred) for n = 1..6. Shows how the energy per
# atom and the cohesive energy converge with n and how the time grows with
# the number of k-points. Same settings as tools/crystal_energies.R.
# Writes kpoints.csv, kpoints.png (static) and kpoints.html (plotly).
# Run from the package folder (about 2.5 min):
#   Rscript tools/demo_kpoints.R [output prefix]
suppressMessages(if (requireNamespace("devtools", quietly = TRUE) && file.exists("DESCRIPTION"))
  devtools::load_all(quiet = TRUE) else library(Ouroboros))
library(ggplot2)
prefix <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(prefix)) prefix <- "kpoints"
hartree_ev <- 27.211386246

f <- system.file("extdata", "cod", "9011998.cif", package = "Ouroboros")
if (!nzchar(f)) f <- file.path("inst", "extdata", "cod", "9011998.cif")
si <- primitive_cell(read_cif(f, expand = "cell"))            # 2 atoms
cell <- pyscf_cell(si, basis = "gth-dzvp", pseudo = "gth-pbe", verbose = 0L)
pbc_dft <- RPySCF::pyscf_import("pbc.dft")

# free Si atom (3P, two unpaired electrons) with the same basis and pseudopotential
atom <- RPySCF::gto_M(atom = "Si 0 0 0", basis = "gth-dzvp", pseudo = "gth-pbe", spin = 2L,
                      verbose = 0L)
af <- RPySCF::pyscf_import("dft")$UKS(atom)
af$xc <- "pbe"
e_atom <- af$kernel()

res <- do.call(rbind, lapply(1:6, function(n) {
  t0 <- Sys.time()
  kpts <- cell$make_kpts(c(n, n, n))
  mf <- pbc_dft$KRKS(cell, kpts)
  mf$xc <- "pbe"
  e <- mf$kernel()
  # band gap from the k-point orbital energies (occupied: 4 bands of 8 electrons)
  eps <- matrix(mf$mo_energy, nrow = nrow(as.matrix(kpts)))    # k-points x bands
  homo <- max(eps[, 4])
  lumo <- min(eps[, 5])
  data.frame(n = n, nk = nrow(as.matrix(kpts)), E_cell_Eh = e, E_atom_Eh = e / 2,
             cohesive_eV = (e_atom - e / 2) * hartree_ev,
             gap_eV = (lumo - homo) * hartree_ev, converged = isTRUE(mf$converged),
             time_s = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1))
}))
# k-point limit: the error falls exponentially with n, so the limit is
# estimated from the last three meshes with the three-point exponential
# formula (as cbs_extrapolate(type = "hf"))
n_last <- utils::tail(seq_len(nrow(res)), 3)
E_limit <- cbs_extrapolate(res$E_atom_Eh[n_last], X = res$n[n_last], type = "hf")
res$error_meV <- (res$E_atom_Eh - E_limit) * hartree_ev * 1000
cat(sprintf("k-point limit %.6f Eh/atom, cohesive energy %.3f eV/atom\n", E_limit,
            (e_atom - E_limit) * hartree_ev))
utils::write.csv(res, paste0(prefix, ".csv"), row.names = FALSE)
print(res, digits = 7)

# Two panels: cohesive energy (with the k-point limit dashed), and the energy
# error per atom against the k-point limit (log)
E_coh_limit <- (e_atom - E_limit) * hartree_ev
d1 <- data.frame(n = res$n, y = res$cohesive_eV)
d2 <- data.frame(n = res$n, y = abs(res$error_meV))
p1 <- ggplot(d1, aes(n, y)) + geom_line(colour = "#2166AC") + geom_point(colour = "#2166AC", size = 2) +
  geom_hline(yintercept = E_coh_limit, linetype = "dashed", colour = "grey40") +
  scale_x_continuous(breaks = 1:6, labels = paste0(1:6, "\u00d7", 1:6, "\u00d7", 1:6)) +
  labs(x = "k-point mesh", y = NULL, title = "Cohesive energy (eV/atom)") + theme_bw()
p2 <- ggplot(d2, aes(n, y)) + geom_line(colour = "#B2182B") + geom_point(colour = "#B2182B", size = 2) +
  scale_y_log10() + scale_x_continuous(breaks = 1:6, labels = paste0(1:6, "\u00d7", 1:6, "\u00d7", 1:6)) +
  labs(x = "k-point mesh", y = NULL, title = "Energy error per atom vs the k-point limit (meV)") +
  theme_bw()
grDevices::png(paste0(prefix, ".png"), width = 9, height = 3.6, units = "in", res = 150)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2)))
print(p1, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p2, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
invisible(grDevices::dev.off())
# interactive version (plot_ly), the two panels joined by subplot()
if (requireNamespace("plotly", quietly = TRUE)) {
  mesh <- paste0(res$n, "\u00d7", res$n, "\u00d7", res$n)
  ax <- list(title = "k-point mesh", tickmode = "array", tickvals = 1:6, ticktext = mesh)
  q1 <- plotly::plot_ly(x = res$n, y = res$cohesive_eV, type = "scatter", mode = "lines+markers",
                        line = list(color = "#2166AC"), marker = list(color = "#2166AC"),
                        text = sprintf("%s: %.4f eV/atom, %d k-points, %.0f s", mesh,
                                       res$cohesive_eV, res$nk, res$time_s),
                        hoverinfo = "text", showlegend = FALSE)
  k <- seq_len(nrow(res))
  q2 <- plotly::plot_ly(x = res$n[k], y = abs(res$error_meV[k]), type = "scatter",
                        mode = "lines+markers", line = list(color = "#B2182B"),
                        marker = list(color = "#B2182B"),
                        text = sprintf("%s: %.1f meV", mesh[k], abs(res$error_meV[k])),
                        hoverinfo = "text", showlegend = FALSE)
  pp <- plotly::subplot(q1, q2, nrows = 1, margin = 0.07, titleX = TRUE)
  # panel titles as annotations above the plot area; the top margin makes
  # room for them (without it they are cut off)
  pp <- plotly::layout(pp, xaxis = ax, xaxis2 = ax, margin = list(t = 60),
    yaxis = list(title = ""), yaxis2 = list(title = "", type = "log"),
    shapes = list(list(type = "line", xref = "x", yref = "y", x0 = 1, x1 = 6,
                       y0 = E_coh_limit, y1 = E_coh_limit,
                       line = list(dash = "dash", color = "grey", width = 1))),
    annotations = list(
      list(text = "<b>Cohesive energy (eV/atom)</b>", x = 0, y = 1, xref = "paper",
           yref = "paper", showarrow = FALSE, xanchor = "left", yanchor = "bottom"),
      list(text = "<b>Energy error per atom vs the k-point limit (meV)</b>", x = 0.535, y = 1,
           xref = "paper", yref = "paper", showarrow = FALSE, xanchor = "left",
           yanchor = "bottom")))
  htmlwidgets::saveWidget(pp, paste0(prefix, ".html"), selfcontained = TRUE)
}
cat("wrote", paste0(prefix, c(".csv", ".png", ".html")), "\n")
