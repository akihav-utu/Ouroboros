# Demo: the viewer controls (axis-locked rotation, in-plane rotation,
# view reset) on formaldehyde with its HOMO (RHF/6-31G*).
# Writes viewer_controls.html to R's temporary directory (tempdir())
# and opens it in the browser.
# Run: demo("controls", package = "Ouroboros")

library(Ouroboros)
library(RPySCF)
library(htmltools)

h2co <- molecule(c("O", "C", "H", "H"), x = c(0.6123, -0.6123, -1.2, -1.2),
                 y = c(0, 0, 0.9430, -0.9430), z = 0, title = "formaldehyde")
mf <- scf_RHF(gto_M(atom = as_atom(h2co), basis = "6-31G*", verbose = 0))
invisible(mf$kernel())
w <- NGLVieweR_mole(mf, width = "720px", height = "540px", material = "glossy") |>
  addOrbital(mf, "HOMO", theme = "cobalt_ruby", nx = 40, ny = 40, nz = 40) |>
  NGLVieweR::stageParameters(backgroundColor = "white", lightIntensity = 1.5,
                             ambientIntensity = 0.2)
rows <- list(c("left drag", "rotate (free)"),
             c("Alt (Option) + left drag", "rotate about one molecule axis only (horizontal drag: vertical axis; vertical drag: horizontal axis)"),
             c("right drag", "rotate in the plane of the screen"),
             c("Alt + right drag", "rotate about the molecule axis nearest to the viewing direction"),
             c("Ctrl + left drag", "translate"),
             c("scroll", "zoom"),
             c("r", "reset the view (click the viewer first)"))
tab <- tags$table(style = "border-collapse: collapse; margin-bottom: 1em;",
                  lapply(rows, function(r) tags$tr(tags$td(style = "padding: 2px 12px 2px 0; font-weight: bold;", r[1]),
                                                   tags$td(r[2]))))
doc <- tagList(
               div(style = "font-family: sans-serif; max-width: 900px; margin: auto;",
                   tags$h2("Viewer controls: formaldehyde HOMO"), tab, w))
page <- save_html_page(doc, file.path(tempdir(), "viewer_controls.html"), title = "Viewer controls")
cat(sprintf("%s: %.1f MB\n", page, file.size(page) / 1e6))
if (interactive()) utils::browseURL(page)
