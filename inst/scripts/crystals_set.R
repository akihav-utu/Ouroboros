# The crystals of the crystals demo (demo("crystals", package = "Ouroboros"))
# and of the energy calculations (tools/crystal_energies.R in the source
# repository), from the COD files in inst/extdata/cod.
#
# crystal_set() returns one entry per crystal (15):
#   title, label   gallery title (with COD ID) and viewer label (HTML)
#   view()         the structure shown
#   view_args      extra arguments of NGLVieweR_crystal()
#   what           first part of the caption
#   energy         NULL (not computed) or the calculation:
#     kind   "cohesive" (free atoms), "ionic" (free ions) or "molecular"
#            (one molecule of the crystal in its crystal geometry)
#     cell() the cell of the calculation; kmesh; smearing (Eh, metals);
#            df "fft" (plane waves, default) or "gdf" (Gaussian density fitting);
#            basis (PySCF name; default gth-dzvp)
#            experiment, experiment_source: the experimental value in the unit
#            of the result (eV/atom for unit "atom", else kJ/mol per unit)
#            and where it is from (approximate values are marked "about")
#     unit   formula unit of the result ("atom", "NaCl", "SiO2", "molecule")

cod_file <- function(id) {
  f <- system.file("extdata", "cod", paste0(id, ".cif"), package = "Ouroboros")
  if (!nzchar(f)) f <- file.path("inst", "extdata", "cod", paste0(id, ".cif"))
  f
}

# Ice: O-H set to `d` (Angstrom) along each O-H direction. The X-ray H
# positions of COD 1011023 give O-H 0.82-0.87 A (X-rays see the bonding
# density, not the proton); neutron diffraction of ice Ih gives about 0.98 A.
ice_oh <- function(m, d = 0.98) {
  for (k in unique(m$molecule)) {
    i <- which(m$molecule == k)
    o <- i[m$symbol[i] == "O"]
    for (h in i[m$symbol[i] == "H"]) {
      v <- unlist(m[h, c("x", "y", "z")]) - unlist(m[o, c("x", "y", "z")])
      m[h, c("x", "y", "z")] <- as.list(unlist(m[o, c("x", "y", "z")]) + v * d / sqrt(sum(v^2)))
    }
  }
  m
}

crystal_set <- function() {
  rc <- function(id, ...) suppressMessages(read_cif(cod_file(id), ...))
  ice <- function(...) ice_oh(rc("1011023", ...))
  doped <- function(id, dopant, host) function() dope_crystal(rc(id, expand = "cell", cells = c(2, 2, 2)), dopant, host = host)
  prim <- function(id) function() primitive_cell(rc(id, expand = "cell"))
  list(
    aspirin = list(cod = "1516479", title = "Aspirin", formula = "C9H8O4",
      view = function() rc("1516479"),
      what = "Four whole molecules; carbon coloured by molecule",
      energy = list(kind = "molecular", cell = function() rc("1516479"), kmesh = c(1, 1, 1), df = "gdf",
                    unit = "molecule")),
    benzene = list(cod = "2100348", title = "Benzene", formula = "C6H6",
      view = function() rc("2100348", cells = c(2, 2, 1)),
      what = "2 \u00d7 2 \u00d7 1 cells",
      energy = list(kind = "molecular", cell = function() rc("2100348"), kmesh = c(1, 1, 1), df = "gdf",
                    unit = "molecule",
                    experiment = 50, experiment_source = "about 50 kJ/mol; sublimation enthalpy corrected to 0 K and for zero-point energy (approximate)")),
    ice = list(cod = "1011023", title = "Ice I<sub>h</sub>", formula = "H2O",
      view = function() ice(cells = c(2, 2, 1)),
      what = paste("Bernal and Fowler's proton-ordered model of ice I<sub>h</sub> (12 molecules",
                   "per cell), 2 \u00d7 2 \u00d7 1 cells; O\u2013H set to 0.98 \u00c5"),
      energy = list(kind = "molecular", cell = function() ice(), kmesh = c(1, 1, 1), df = "gdf", basis = "gth-tzv2p",
                    unit = "molecule",
                    experiment = 59, experiment_source = "about 59 kJ/mol; sublimation enthalpy corrected to 0 K and for zero-point energy (approximate)")),
    rock_salt = list(cod = "1000041", title = "Rock salt", formula = "NaCl",
      view = function() rc("1000041", expand = "cell"),
      view_args = list(representation = "spacefill", param = list(radiusScale = 0.5)),
      what = "Unit cell with the ions on its faces, edges and corners",
      energy = list(kind = "ionic", cell = prim("1000041"), kmesh = c(4, 4, 4), df = "gdf",
                    ions = c(Na = 1L, Cl = -1L), unit = "NaCl",
                    experiment = 787, experiment_source = "Born-Haber cycle")),
    quartz = list(cod = "1526860", title = "\u03b1-Quartz", formula = "SiO2",
      view = function() rc("1526860", expand = "cell", cells = c(2, 2, 2)),
      what = "2 \u00d7 2 \u00d7 2 cells, network solid",
      energy = list(kind = "cohesive", cell = function() rc("1526860", expand = "cell"),
                    kmesh = c(2, 2, 2), df = "gdf", basis = "gth-tzv2p",
                    unit = "SiO2",
                    experiment = 1860, experiment_source = "about 1860 kJ/mol; enthalpies of formation of quartz, Si(g) and O(g) at 298 K")),
    gold = list(cod = "9008463", title = "Gold", formula = "Au",
      view = function() rc("9008463", expand = "cell", cells = c(2, 2, 2)),
      view_args = list(representation = "spacefill", param = list(radiusScale = 0.6)),
      what = "2 \u00d7 2 \u00d7 2 cells, face-centred cubic metal",
      energy = list(kind = "cohesive", cell = prim("9008463"), kmesh = c(6, 6, 6),
                    smearing = 0.01, unit = "atom",
                    experiment = 3.81, experiment_source = "Kittel, Introduction to Solid State Physics, Table 3.1")),
    aluminium = list(cod = "9008460", title = "Aluminium", formula = "Al",
      view = function() rc("9008460", expand = "cell", cells = c(2, 2, 2)),
      view_args = list(representation = "spacefill", param = list(radiusScale = 0.6)),
      what = "2 \u00d7 2 \u00d7 2 cells, face-centred cubic metal (a free-electron-like metal)",
      energy = list(kind = "cohesive", cell = prim("9008460"), kmesh = c(10, 10, 10),
                    smearing = 0.01, unit = "atom",
                    experiment = 3.39, experiment_source = "Kittel, Introduction to Solid State Physics, Table 3.1")),
    graphite = list(cod = "9011577", title = "Graphite", formula = "C",
      view = function() rc("9011577", expand = "cell", cells = c(4, 4, 2)),
      what = "4 \u00d7 4 \u00d7 2 cells; A and B sites of the layers in two colours",
      energy = list(kind = "cohesive", cell = function() rc("9011577", expand = "cell"),
                    kmesh = c(6, 6, 2), df = "gdf", smearing = 0.005,
                    unit = "atom")),
    diamond = list(cod = "9011997", title = "Diamond", formula = "C",
      view = function() rc("9011997", expand = "cell", cells = c(2, 2, 2)),
      what = "2 \u00d7 2 \u00d7 2 cells; the two face-centred sublattices in two colours",
      energy = list(kind = "cohesive", cell = prim("9011997"), kmesh = c(6, 6, 6), unit = "atom",
                    experiment = 7.37, experiment_source = "Kittel, Introduction to Solid State Physics, Table 3.1")),
    silicon = list(cod = "9011998", title = "Silicon", formula = "Si",
      view = function() rc("9011998", expand = "cell", cells = c(2, 2, 2)),
      what = "2 \u00d7 2 \u00d7 2 cells (diamond structure); the two sublattices in two colours",
      energy = list(kind = "cohesive", cell = prim("9011998"), kmesh = c(6, 6, 6), unit = "atom",
                    experiment = 4.63, experiment_source = "Kittel, Introduction to Solid State Physics, Table 3.1")),
    si_p = list(cod = "9011998", title = "Silicon, P-doped (n-type)", formula = "Si63P",
      view = doped("9011998", "P", "Si"),
      what = "One P in 2 \u00d7 2 \u00d7 2 cells (64 sites, 1.6 at.%); P is a donor: one electron more than Si",
      dopant_note = paste("No energy: one dopant in 64 atoms changes the cohesive energy",
                            "per atom by less than the error of the method.")),
    si_b = list(cod = "9011998", title = "Silicon, B-doped (p-type)", formula = "Si63B",
      view = doped("9011998", "B", "Si"),
      what = "One B in 2 \u00d7 2 \u00d7 2 cells (64 sites, 1.6 at.%); B is an acceptor: one electron less than Si",
      dopant_note = paste("No energy: one dopant in 64 atoms changes the cohesive energy",
                            "per atom by less than the error of the method.")),
    germanium = list(cod = "9011999", title = "Germanium", formula = "Ge",
      view = function() rc("9011999", expand = "cell", cells = c(2, 2, 2)),
      what = "2 \u00d7 2 \u00d7 2 cells (diamond structure); the two sublattices in two colours",
      energy = list(kind = "cohesive", cell = prim("9011999"), kmesh = c(6, 6, 6), df = "gdf",
                    unit = "atom",
                    experiment = 3.85, experiment_source = "Kittel, Introduction to Solid State Physics, Table 3.1")),
    ge_as = list(cod = "9011999", title = "Germanium, As-doped (n-type)", formula = "Ge63As",
      view = doped("9011999", "As", "Ge"),
      what = "One As in 2 \u00d7 2 \u00d7 2 cells (64 sites, 1.6 at.%); As is a donor",
      dopant_note = paste("No energy: one dopant in 64 atoms changes the cohesive energy",
                            "per atom by less than the error of the method.")),
    ge_ga = list(cod = "9011999", title = "Germanium, Ga-doped (p-type)", formula = "Ge63Ga",
      view = doped("9011999", "Ga", "Ge"),
      what = "One Ga in 2 \u00d7 2 \u00d7 2 cells (64 sites, 1.6 at.%); Ga is an acceptor",
      dopant_note = paste("No energy: one dopant in 64 atoms changes the cohesive energy",
                            "per atom by less than the error of the method."))
  )
}
