# Streptavidin with biotin, quantum chemistry on the binding site:
# ligand-residue interaction energies (B3LYP-D4/def2-SVP, counterpoise), the
# electrostatic potential of biotin and of the protein on its surface.
# Needs RPySCF, and the Python packages dftd4 and openmm. Run from the
# package root (the full scan of 16 residues takes about half an hour on a
# laptop; set OUROBOROS_RESIDUES to a comma-separated subset):
#   Rscript tools/demo_streptavidin_qm.R [output directory]
library(Ouroboros)
library(RPySCF)
out <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(out)) out <- "."
save <- function(w, file, title) {
  htmlwidgets::saveWidget(w, file.path(out, file), selfcontained = TRUE, title = title)
}
sav <- rcsb_structure("3RY2")
site <- binding_site(sav, "BTN", cutoff = 4)
res <- Sys.getenv("OUROBOROS_RESIDUES")
res <- if (nzchar(res)) strsplit(res, ",")[[1]] else NULL

# 1. Interaction energies, as a bar chart and as residue colours
ie <- interaction_energies(site, residues = res)
print(ie[c("residue", "distance", "charge", "e_int", "e_scf", "e_disp")])
saveRDS(ie, file.path(out, "streptavidin_interactions.rds"))
if (requireNamespace("ggplot2", quietly = TRUE)) {
  ggplot2::ggsave(file.path(out, "streptavidin_interactions.png"), plot_interactions(ie),
                  width = 7, height = 1.5 + 0.35 * nrow(ie), dpi = 120)
}
save(NGLVieweR_structure(sav, color = "lightgrey", param = list(opacity = 0.5)) |>
       addBindingSite(site, values = ie) |>
       NGLVieweR::stageParameters(backgroundColor = "white"),
     "streptavidin_interactions.html", "Biotin-residue interaction energies (3RY2)")

# 2. Electrostatic potential of biotin, and of the protein on biotin's surface
lig <- site_fragments(site)$ligand
mol <- gto_M(atom = as_atom(lig), basis = "def2-svp", charge = attr(lig, "charge"), verbose = 0L)
mf <- dft_RKS(mol); mf$xc <- "b3lyp"; mf <- mf$density_fit(); invisible(mf$kernel())
mm <- protein_charges(sav, exclude = site)
save(NGLVieweR_structure(sav, color = "lightgrey", param = list(opacity = 0.4)) |>
       addBindingSite(site, contacts = FALSE) |> addMep(mf) |>
       NGLVieweR::stageParameters(backgroundColor = "white"),
     "biotin_mep.html", "Biotin: its own electrostatic potential")
save(NGLVieweR_structure(sav, color = "lightgrey", param = list(opacity = 0.4)) |>
       addBindingSite(site, contacts = FALSE) |> addMep(mf, point_charges = mm) |>
       NGLVieweR::stageParameters(backgroundColor = "white"),
     "biotin_protein_potential.html", "Biotin surface: potential of the protein")
