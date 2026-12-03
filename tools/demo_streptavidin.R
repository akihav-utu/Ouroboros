# Streptavidin with biotin: elastic network modes, superposition and the
# binding site, as HTML pages for a browser check. Needs a network
# connection (RCSB PDB). Run from the package root:
#   Rscript tools/demo_streptavidin.R [output directory]
library(Ouroboros)
out <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(out)) out <- "."
save <- function(w, file, title) {
  htmlwidgets::saveWidget(w, file.path(out, file), selfcontained = TRUE, title = title)
}

sav <- rcsb_structure("3RY2")       # wild-type core streptavidin-biotin, 0.95 A
old <- rcsb_structure("1STP")       # the first streptavidin-biotin structure, 2.6 A

# 1. Elastic network modes: slowest mode as an animation, fluctuations vs B
anm <- anm_modes(sav)
print(anm)
save(NGLVieweR_structure(sav, representation = NULL) |>
       addNormalMode(anm, mode = 1, interpolateType = "linear") |>
       NGLVieweR::stageParameters(backgroundColor = "white"),
     "streptavidin_anm_mode1.html", "Streptavidin 3RY2, ANM mode 1")
if (requireNamespace("ggplot2", quietly = TRUE)) {
  ggplot2::ggsave(file.path(out, "streptavidin_anm_fluctuations.png"),
                  plot_fluctuations(anm), width = 7, height = 5, dpi = 120)
}

# 2. Superposition: 1STP on 3RY2, coloured by Calpha deviation (white 0 to red 3 A)
al <- align_structures(old, sav)
print(al)
save(NGLVieweR_structure(sav, color = "lightgrey") |>
       addStructure(al, color = "deviation") |>
       NGLVieweR::stageParameters(backgroundColor = "white"),
     "streptavidin_1stp_on_3ry2.html", "1STP superposed on 3RY2")

# 3. The biotin binding site: in the protein, and as the capped cluster
site <- binding_site(sav, "BTN", cutoff = 4)
print(site)
save(NGLVieweR_structure(sav, color = "lightgrey", param = list(opacity = 0.6)) |>
       addBindingSite(site) |>
       NGLVieweR::stageParameters(backgroundColor = "white"),
     "streptavidin_biotin_site.html", "Biotin site in 3RY2")
save(NGLVieweR_mole(site) |> NGLVieweR::stageParameters(backgroundColor = "white"),
     "streptavidin_site_cluster.html", "Biotin site cluster (H added, capped)")
write_sdf(site, file.path(out, "streptavidin_biotin_site.sdf"))
