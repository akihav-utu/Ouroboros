# GFP S65T: the chromophore in vacuum and in the protein (QM/MM with point
# charges). TDA-CAM-B3LYP/6-31G on the chromophore with acetyl and
# N-methylamide caps; the protein as Amber ff14SB point charges (OpenMM), with
# hydrogens on the residues within 6 Angstrom. Shows the difference density
# of the bright state. Needs RPySCF and the Python package openmm; each
# calculation takes about 4 minutes on a laptop. Run from the package root:
#   Rscript tools/demo_gfp.R [output directory]
library(Ouroboros)
library(RPySCF)
out <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(out)) out <- "."

gfp <- rcsb_structure("1EMA")                       # GFP S65T, 1.9 A
qm <- binding_site(gfp, "CRO", cutoff = 0, deprotonate = "OH", cap = "CH3")  # phenolate
mm <- protein_charges(gfp, exclude = qm)            # His148 becomes HID (H-bond to O-)
mol <- gto_M(atom = as_atom(qm), basis = "6-31g", charge = attr(qm, "charge"), verbose = 0L)

excite <- function(embed) {
  mf <- dft_RKS(mol); mf$xc <- "camb3lyp"; mf <- mf$density_fit()
  if (embed) mf <- qmmm_mm_charge(mf, as.matrix(mm[c("x", "y", "z")]), mm$charge,
                                  unit = "Angstrom")
  invisible(mf$kernel())
  td <- mf$TDA(); td$nstates <- 2L
  td$conv_tol <- 1e-3        # residual norm; energies converge to about 1e-6 Eh
  invisible(td$kernel())
  td
}
for (where in c("vacuum", "protein")) {
  td <- excite(where == "protein")
  s <- td_spectrum(td)$sticks
  print(cbind(where = where, s[c("state", "energy_ev", "wavelength_nm", "f")]))
  bright <- which.max(s$f)
  w <- NGLVieweR_structure(gfp, color = "lightgrey", param = list(opacity = 0.4)) |>
    addBindingSite(qm) |>
    addExcitationDensity(td, bright, "difference", isolevel = 0.0015)
  if (where == "protein") w <- addPointCharges(w, mm, min_charge = 0.4)
  htmlwidgets::saveWidget(NGLVieweR::stageParameters(w, backgroundColor = "white"),
                          file.path(out, paste0("gfp_chromophore_", where, ".html")),
                          selfcontained = TRUE,
                          title = paste("GFP S65T chromophore, bright state,", where))
}
