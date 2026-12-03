# Demo: water RHF/6-31G* orbitals HOMO-3 ... LUMO+1 as a gallery: one NGL
# viewer (one WebGL context) draws every orbital in turn and keeps a picture
# of it; clicking a picture loads that orbital into the viewer.
# Writes water_orbital_gallery.html to R's temporary directory (tempdir())
# and opens it in the browser.
# Run: demo("water_orbital_gallery", package = "Ouroboros")

library(Ouroboros)
library(RPySCF)
library(htmltools)

mol <- gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
             basis = "6-31G*", verbose = 0)
mf <- scf_RHF(mol)
invisible(mf$kernel())

tab <- mo_table(mf)
orbitals <- c("HOMO-3", "HOMO-2", "HOMO-1", "HOMO", "LUMO", "LUMO+1")
# one ordinary viewer per orbital; NGLVieweR_gallery() shows them all in one
views <- lapply(orbitals, function(o) {
  NGLVieweR_mole(mf, width = "720px", height = "540px") |>
    NGLVieweR::stageParameters(backgroundColor = "white") |>
    addCube(orbital_cube(mf, o, nx = 40, ny = 40, nz = 40), isolevel = 0.05,
            color = c("#2166ac", "#b2182b"), opacity = 0.85, name = o, digits = 3)
})
row <- tab[match(orbitals, tab$label), ]
g <- NGLVieweR_gallery(views, titles = orbitals,
                       captions = sprintf("orbital %d, %.2f eV", row$orbital, row$energy_ev),
                       ncol = 3)
doc <- tagList(
               div(style = "font-family: sans-serif; max-width: 1200px; margin: auto;",
                   tags$h2("Water RHF/6-31G* orbitals"),
                   tags$p(HTML("Isosurfaces at &plusmn;0.05 (blue positive, red negative).")), g))
page <- save_html_page(doc, file.path(tempdir(), "water_orbital_gallery.html"), title = "Water orbitals")
cat(sprintf("%s: %.1f MB\n", page, file.size(page) / 1e6))
if (interactive()) utils::browseURL(page)
