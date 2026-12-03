# Demo: the colour scales of color_scale() on the electrostatic potential of
# water (B3LYP/aug-cc-pVDZ) on the 0.002 e/Bohr^3 density surface, as a
# gallery: "rwb" (NGL's red-white-blue, the addMep() default) and
# "gaussview" (the GaussView rainbow), both red = negative. Writes
# color_scales.html to R's temporary directory (tempdir())
# and opens it in the browser.
# Run: demo("color_scales", package = "Ouroboros")

library(Ouroboros)
library(RPySCF)
library(htmltools)

h2o <- molecule(c("O", "H", "H"), x = 0, y = c(0, 0.7572, -0.7572),
                z = c(0.1173, -0.4692, -0.4692), title = "water")
mol <- gto_M(atom = as_atom(h2o), basis = "aug-cc-pvdz", verbose = 0)
mf <- dft_RKS(mol)
mf$xc <- "b3lyp"
invisible(mf$kernel())

rho <- density_cube(mf, nx = 50, ny = 50, nz = 50, margin = 5)
pot <- mep_cube(mf, nx = 50, ny = 50, nz = 50, margin = 5)
dom <- mep_domain(rho, pot, 0.002)
# one ordinary viewer per scale, from the same two cubes; NGLVieweR_gallery()
# shows them all in one
scales <- color_scales()
views <- lapply(scales, function(sc) {
  NGLVieweR_mole(mf, width = "720px", height = "540px") |>
    NGLVieweR::stageParameters(backgroundColor = "white") |>
    addMep(density = rho, potential = pot, isolevel = 0.002, domain = dom,
           colorScale = sc, name = sc)
})
g <- NGLVieweR_gallery(views, titles = scales,
                       captions = paste(scales, "\u2013 red = negative (electron rich), blue = positive"),
                       ncol = 2)
doc <- tagList(div(style = "font-family: sans-serif; max-width: 1000px; margin: auto;",
  tags$h2("Colour scales: water MEP (B3LYP/aug-cc-pVDZ)"),
  tags$p(HTML(sprintf(paste(
    "Potential on the &rho; = 0.002 e/Bohr&sup3; surface, &plusmn;%.3f Eh/e",
    "(%.0f kcal/mol). rwb: NGL's red-white-blue (white = 0);",
    "gaussview: red, orange, yellow, green (0), turquoise, blue."),
    dom[2], dom[2] * 627.5095))), g))
page <- save_html_page(doc, file.path(tempdir(), "color_scales.html"), title = "Colour scales")
cat(sprintf("%s: %.1f MB\n", page, file.size(page) / 1e6))
if (interactive()) utils::browseURL(page)
