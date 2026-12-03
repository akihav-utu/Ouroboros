# Demo: surface themes (colours and materials of the two signs) on the
# HOMO and LUMO of formaldehyde, RHF/6-31G*, as a gallery: one NGL viewer
# draws every item in turn and keeps a picture; clicking a picture loads it.
# Writes orbital_themes.html to R's temporary directory (tempdir())
# and opens it in the browser.
# Run: demo("orbital_themes", package = "Ouroboros")

library(Ouroboros)
library(RPySCF)
library(htmltools)

h2co <- molecule(c("O", "C", "H", "H"), x = c(0.6123, -0.6123, -1.2, -1.2),
                 y = c(0, 0, 0.9430, -0.9430), z = 0, title = "formaldehyde")
mol <- gto_M(atom = as_atom(h2co), basis = "6-31G*", verbose = 0)
mf <- scf_RHF(mol)
invisible(mf$kernel())

themes <- surface_themes()
cubes <- lapply(c(HOMO = "HOMO", LUMO = "LUMO"), function(o) {
  orbital_cube(mf, o, nx = 40, ny = 40, nz = 40)
})
# Caption: colour and opacity of each sign, positive first (the surface
# default opacity is 0.6 when the theme's material sets none)
theme_caption <- function(th) {
  st <- surface_theme(th)
  op <- vapply(st$material, function(m) if (is.null(m$opacity)) 0.6 else m$opacity, numeric(1))
  if (op[1] == op[2]) {
    sprintf("%s / %s, opacity %s", st$color[1], st$color[2], format(op[1]))
  } else {
    paste(sprintf("%s (opacity %s)", st$color, format(op)), collapse = " / ")
  }
}
# one ordinary viewer per theme and orbital; NGLVieweR_gallery() shows them
# all in one (the stage settings are those of the first viewer)
grid <- expand.grid(o = names(cubes), th = themes, stringsAsFactors = FALSE)
views <- Map(function(th, o) {
  NGLVieweR_mole(mf, width = "720px", height = "540px", material = "glossy") |>
    NGLVieweR::stageParameters(backgroundColor = "white", lightIntensity = 1.5,
                               ambientIntensity = 0.2) |>
    addCube(cubes[[o]], isolevel = 0.05, theme = th, name = o, digits = 3)
}, grid$th, grid$o)
g <- NGLVieweR_gallery(unname(views), titles = paste(grid$th, grid$o),
                       captions = vapply(grid$th, theme_caption, ""), ncol = 4)
doc <- tagList(
               div(style = "font-family: sans-serif; max-width: 1200px; margin: auto;",
                   tags$h2("Surface themes: formaldehyde HOMO and LUMO (RHF/6-31G*)"),
                   tags$p(HTML(paste(
                     "Isosurfaces at &plusmn;0.05; positive lobe first colour.",
                     "cobalt_ruby: deep cobalt blue and ruby red glass (Kartio),",
                     "opacity 0.8, inner lobes visible;",
                     "egyptian_*: gilded Egyptian gold with polished-stone turquoise or smalt;",
                     "orange_turquoise, green_orange, violet_yellow:",
                     "the colour pairs of the example pages (HF fig. 7.5, post-HF fig. 7.1);",
                     "red_green: their red with the green of green; red_lightblue: the pair of",
                     "the orbital galleries; green: one colour for orbitals whose phase does",
                     "not matter. The colder colour is the positive one.",
                     "Light intensity 1.5, ambient 0.2."))), g))
page <- save_html_page(doc, file.path(tempdir(), "orbital_themes.html"), title = "Orbital surface themes")
cat(sprintf("%s: %.1f MB\n", page, file.size(page) / 1e6))
if (interactive()) utils::browseURL(page)
