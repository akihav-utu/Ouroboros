# Crystal structures from the COD with read_cif() and NGLVieweR_crystal():
# molecular crystals, an ionic crystal, networks, a metal and doped
# semiconductors (dope_crystal()), with cohesive and lattice energies from
# periodic DFT (computed with tools/crystal_energies.R of the source
# repository and stored in extdata/cod/crystal_energies.csv). Molecular
# crystals show double bonds when RDKit is available (guess_bond_orders()).
# The crystals are defined in scripts/crystals_set.R of the package.
# Writes crystals.html (one gallery page) to R's temporary directory
# (tempdir()) and opens it in the browser. Uses the CIF files bundled in
# extdata/cod (no network needed).
#   demo("crystals", package = "Ouroboros")
library(Ouroboros)
source(system.file("scripts", "crystals_set.R", package = "Ouroboros"))
out <- file.path(tempdir(), "crystals.html")

set <- crystal_set()
ef <- system.file("extdata", "cod", "crystal_energies.csv", package = "Ouroboros")
energies <- if (file.exists(ef)) utils::read.csv(ef, stringsAsFactors = FALSE) else NULL

# Experimental values for comparison: columns experiment and
# experiment_source of crystal_energies.csv (set in scripts/crystals_set.R)
reference_text <- function(e) {
  if (is.null(e$experiment) || is.na(e$experiment)) return(NA_character_)
  approx <- grepl("^about", e$experiment_source)
  sprintf("%s%s %s", if (approx) "about " else "",
          format(e$experiment, trim = TRUE),
          if (e$unit == "atom") "eV/atom" else "kJ/mol")
}

html_formula <- function(f) gsub("([0-9]+)", "<sub>\\1</sub>", f)
unit_html <- c(atom = "atom", NaCl = "NaCl", SiO2 = "SiO<sub>2</sub>", molecule = "molecule")

energy_text <- function(nm) {
  e <- if (!is.null(energies)) energies[energies$name == nm, ]
  s <- set[[nm]]
  if (is.null(s$energy)) {
    return(if (!is.null(s$dopant_note)) s$dopant_note else "")
  }
  if (is.null(e) || !nrow(e)) return("Energy not computed (the calculation takes over 10 min).")
  r <- reference_text(e)
  ref <- if (!is.na(r)) paste0("; experiment ", r) else ""
  method <- sprintf("PBE/%s, %s k-points", e$basis, gsub("x", "\u00d7", e$kmesh))
  switch(e$kind,
    cohesive = if (e$unit == "atom") {
      sprintf("<b>Cohesive energy</b> %.2f eV/atom (%.0f kJ/mol)%s. %s.", e$energy_eV_per_atom,
              e$energy_kJmol, ref, method)
    } else {
      sprintf("<b>Cohesive energy</b> %.0f kJ/mol per %s (%.2f eV/atom)%s. %s.", e$energy_kJmol,
              unit_html[[e$unit]], e$energy_eV_per_atom, ref, method)
    },
    ionic = sprintf("<b>Lattice energy</b> %.0f kJ/mol (to Na<sup>+</sup> + Cl<sup>\u2212</sup>)%s. %s.",
                    e$energy_kJmol, ref, method),
    molecular = sprintf(paste0("<b>Lattice energy</b> %.1f kJ/mol per molecule (rigid molecules)%s. ",
                               "%s%s."), e$energy_kJmol, ref, method,
                        if (nm != "ice") "; PBE has no dispersion, so it underbinds" else ""))
}

cap <- function(m, what) {
  ce <- attr(m, "cell")
  sprintf("%s. %s (No. %d), a = %.3f, b = %.3f, c = %.3f \u00c5; %d atoms.", what,
          ce$spacegroup, ce$spacegroup_number, ce$a, ce$b, ce$c, nrow(m))
}

structures <- lapply(set, function(s) s$view())
views <- Map(function(s, m) do.call(NGLVieweR_crystal, c(list(m), s$view_args)), set, structures)
titles <- vapply(set, function(s) sprintf("%s (COD %s)", s$title, s$cod), "")
labels <- vapply(set, function(s) {
  type <- regmatches(s$title, regexpr("[np]-type", s$title))
  sprintf("%s (%s%s)", sub("\\s*\\([np]-type\\)", "", s$title), html_formula(s$formula),
          if (length(type)) paste0(", ", type) else "")
}, "")
captions <- vapply(names(set), function(nm) {
  paste(cap(structures[[nm]], set[[nm]]$what), energy_text(nm))
}, "")

intro <- htmltools::div(class = "ouroboros-intro", style = "max-width: 960px; margin-bottom: 0.6em;",
  htmltools::HTML(paste(
    "Crystal structures from the Crystallography Open Database (COD), read with",
    "<code>read_cif()</code> and shown with <code>NGLVieweR_crystal()</code>: molecular crystals",
    "(aspirin, benzene, ice), an ionic crystal (rock salt), covalent networks (quartz, graphite,",
    "diamond, silicon, germanium), metals (gold, aluminium) and n- and p-doped silicon and germanium",
    "(<code>dope_crystal()</code>; dopants as larger spheres). The unit cell is drawn as a box.",
    "Cohesive and lattice energies are from periodic DFT with PySCF (PBE, GTH pseudopotentials),",
    "at the experimental structures; they are illustrations of the method, accurate to a few",
    "tenths of an eV per atom. Click a picture to load the crystal into the viewer.")))

g <- NGLVieweR_gallery(unname(views), titles = unname(titles), captions = unname(captions),
                       labels = unname(labels))
page <- htmltools::browsable(htmltools::tagList(intro, g))
save_html_page(page, out, title = "Crystal structures from the COD")
cat("wrote", out, "\n")
if (interactive()) utils::browseURL(out)
