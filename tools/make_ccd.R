# Downloads the wwPDB Chemical Component Dictionary entries of the 20
# standard amino acids into inst/extdata/ccd/ (used by rcsb_chem_comp() and
# binding_site() without a network connection). Run from the package root:
#   Rscript tools/make_ccd.R
ids <- c("ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
         "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL")
dir.create(file.path("inst", "extdata", "ccd"), recursive = TRUE, showWarnings = FALSE)
for (id in ids) {
  utils::download.file(sprintf("https://files.rcsb.org/ligands/download/%s.cif", id),
                       file.path("inst", "extdata", "ccd", paste0(id, ".cif")),
                       quiet = TRUE, mode = "wb")
}
cat("Downloaded", length(ids), "CCD entries on", format(Sys.Date()), "\n")
