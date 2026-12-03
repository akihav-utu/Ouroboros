# The molecule libraries as gallery pages: all molecules of a library in one
# viewer, with a picture grid below it (click a picture to load it).
#
#   Rscript tools/demo_molecule_library.R
#     writes molecule_library.html (40 molecules) and
#     biomolecule_library.html (nucleobases and amino acids, 28)

library(Ouroboros)

hint <- "Click a picture to load the molecule into the viewer."
save_html_page(NGLVieweR_library(hint = hint),
               file.path(getwd(), "molecule_library.html"),
               title = "Ouroboros molecule library")
save_html_page(NGLVieweR_library("biomolecules", hint = hint),
               file.path(getwd(), "biomolecule_library.html"),
               title = "Ouroboros nucleobases and amino acids")
