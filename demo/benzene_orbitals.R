# Demo: benzene's degenerate pi orbitals. HOMO/HOMO-1 (e1g) and LUMO/LUMO+1
# (e2u) are degenerate pairs; any rotation within a pair is an equally valid
# solution, so single orbitals from a calculation without symmetry look
# lopsided. With an exactly hexagonal geometry and symmetry = TRUE, PySCF
# detects D6h, works in its subgroup D2h and returns symmetry-adapted
# orbitals (B2g/B3g, Au/B1u). The density of the HOMO pair is fully
# symmetric with or without symmetry.
# Writes benzene_orbitals.html to R's temporary directory (tempdir())
# and opens it in the browser.
# Run: demo("benzene_orbitals", package = "Ouroboros")

library(Ouroboros)
library(RPySCF)
library(htmltools)


# Ideal D6h geometry: C-C 1.39 A, C-H 1.09 A, in the xy plane
a <- (0:5) * pi / 3
bz <- molecule(rep(c("C", "H"), each = 6),
               x = c(1.39 * cos(a), 2.48 * cos(a)), y = c(1.39 * sin(a), 2.48 * sin(a)),
               z = 0, title = "benzene")
mol <- gto_M(atom = as_atom(bz), basis = "6-31g*", symmetry = TRUE, verbose = 0)
mf <- scf_RHF(mol)
invisible(mf$kernel())

symm <- pyscf_import("symm")
tab <- mo_table(mf)
tab$irrep <- as.vector(symm$label_orb_symm(mol, mol$irrep_name, mol$symm_orb, mf$mo_coeff))

# one ordinary viewer per picture; NGLVieweR_gallery() shows them all in one
viewer <- function(cube, ...) {
  NGLVieweR_mole(mf, width = "720px", height = "540px") |>
    NGLVieweR::stageParameters(backgroundColor = "white") |>
    addCube(cube, opacity = 0.85, digits = 3, ...)
}
orbitals <- c("HOMO-1", "HOMO", "LUMO", "LUMO+1")
row <- tab[match(orbitals, tab$label), ]
views <- lapply(orbitals, function(o) {
  viewer(orbital_cube(mf, o, nx = 40, ny = 40, nz = 40), isolevel = 0.04,
         color = c("#2166ac", "#b2182b"), name = o)
})
pair <- orbital_cube(mf, "HOMO", nx = 40, ny = 40, nz = 40)^2 +
  orbital_cube(mf, "HOMO-1", nx = 40, ny = 40, nz = 40)^2
views <- c(views, list(viewer(pair, isolevel = 0.0016, sign = "positive", color = "#1b7837",
                              name = "pair")))
g <- NGLVieweR_gallery(views,
                       titles = c(sprintf("%s (%s)", orbitals, row$irrep), "HOMO pair density"),
                       captions = c(sprintf("%.4f eV", row$energy_ev),
                                    "|HOMO|&sup2; + |HOMO&minus;1|&sup2;"),
                       ncol = 5)
doc <- tagList(
               div(style = "font-family: sans-serif; max-width: 1200px; margin: auto;",
                   tags$h2("Benzene RHF/6-31G* &pi; orbitals (D6h geometry, symmetry on)"),
                   tags$p(HTML(paste(
                     "HOMO-1/HOMO (e<sub>1g</sub>) and LUMO/LUMO+1 (e<sub>2u</sub>) are",
                     "degenerate pairs; PySCF labels them in its subgroup D<sub>2h</sub>.",
                     "Isosurfaces at &plusmn;0.04 (blue positive, red negative). The last picture",
                     "is the density of the HOMO pair, which has the full six-fold symmetry."))),
                   g))
page <- save_html_page(doc, file.path(tempdir(), "benzene_orbitals.html"), title = "Benzene pi orbitals")
cat(sprintf("%s: %.1f MB\n", page, file.size(page) / 1e6))
if (interactive()) utils::browseURL(page)
