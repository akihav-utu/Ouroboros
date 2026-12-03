# Cohesive and lattice energies of the crystals of inst/scripts/crystals_set.R
# with periodic DFT (PySCF through RPySCF): PBE, GTH pseudopotentials
# (gth-pbe) and PySCF's gth-dzvp basis (DZVP-MOLOPT-SR-GTH for gold, which
# gth-dzvp lacks), k-point meshes and integral schemes (plane-wave FFT or
# Gaussian density fitting) as given in crystals_set.R. Results go to
# inst/extdata/cod/crystal_energies.csv (one row per crystal), which the
# demo (demo("crystals", package = "Ouroboros")) reads.
#
#   Rscript tools/crystal_energies.R [name ...]
#
# Without names, the crystals not yet in the file are computed, one after
# another; each takes 0.5-4 minutes (see the time_s column).
#
# Energies:
#   cohesive   E_coh  = (sum of free-atom energies - E_cell) / units
#   ionic      E_latt = (sum of free-ion energies  - E_cell) / units
#   molecular  E_latt = E_molecule - E_cell / Z, the molecule in its crystal
#              geometry (rigid molecules; no relaxation of the free molecule)
# Free atoms: spin-polarised (UKS) ground-state multiplicities.
suppressMessages(if (requireNamespace("devtools", quietly = TRUE) && file.exists("DESCRIPTION"))
  devtools::load_all(quiet = TRUE) else library(Ouroboros))
source(if (file.exists("inst/scripts/crystals_set.R")) "inst/scripts/crystals_set.R" else
  system.file("scripts", "crystals_set.R", package = "Ouroboros"))

out <- file.path("inst", "extdata", "cod", "crystal_energies.csv")
set <- crystal_set()
todo <- commandArgs(trailingOnly = TRUE)
old <- if (file.exists(out)) utils::read.csv(out, stringsAsFactors = FALSE) else NULL
if (!length(todo)) {
  todo <- names(Filter(function(s) !is.null(s$energy), set))
  todo <- setdiff(todo, old$name)
}

xc <- "pbe"
pseudo <- "gth-pbe"
basis_name <- "gth-dzvp"
hartree_kj <- 2625.499639    # kJ/mol per hartree
hartree_ev <- 27.211386246   # eV per hartree
spin_free_atom <- c(H = 1L, B = 1L, C = 2L, N = 3L, O = 2L, Na = 1L, Al = 1L, Si = 2L, P = 3L,
                    Cl = 1L, Ga = 1L, Ge = 2L, As = 3L, Au = 1L)

# Basis per element. gth-dzvp (GTH_BASIS_SETS) is used rather than the
# MOLOPT-SR sets: its free atoms are within 3 mEh of gth-qzv3p, while
# DZVP-MOLOPT-SR leaves the carbon atom 39 mEh (1 eV) too high, which shows up
# directly in the cohesive energy. gth-dzvp has no gold; the gold
# DZVP-MOLOPT-SR-GTH-q11 set is taken from PySCF's copy of CP2K's
# BASIS_MOLOPT (its free atom is within 0.4 mEh of TZV2P-MOLOPT-PBE-GTH-q11).
basis_for <- function(symbols, name = basis_name) {
  b <- stats::setNames(as.list(rep(name, length(symbols))), symbols)
  if ("Au" %in% symbols) {
    d <- dirname(RPySCF::pyscf_import("pbc.gto.basis")$`__file__`)
    lines <- readLines(file.path(d, "BASIS_MOLOPT"))
    i <- grep("^\\s*Au DZVP-MOLOPT-SR-GTH", lines)[1]
    nexp <- as.integer(strsplit(trimws(lines[i + 2]), "\\s+")[[1]][4])
    f <- tempfile(fileext = ".cp2k")
    writeLines(lines[i:(i + 2 + nexp)], f)
    b$Au <- RPySCF::pyscf_import("pbc.gto.basis")$load(f, "Au")
  }
  b
}

pbc_dft <- RPySCF::pyscf_import("pbc.dft")
pbc_scf <- RPySCF::pyscf_import("pbc.scf")
mol_dft <- RPySCF::pyscf_import("dft")

cell_energy <- function(m, e) {
  sym <- unique(m$symbol)
  cell <- pyscf_cell(m, basis = basis_for(sym, e$basis %||% basis_name), pseudo = pseudo, verbose = 0L)
  kpts <- cell$make_kpts(as.integer(e$kmesh))
  mf <- pbc_dft$KRKS(cell, kpts)
  if (identical(e$df, "gdf")) mf <- mf$density_fit()   # else plane-wave FFT (FFTDF)
  mf$xc <- xc
  if (!is.null(e$smearing)) mf <- pbc_scf$addons$smearing_(mf, sigma = e$smearing, method = "fermi")
  en <- mf$kernel()
  if (!isTRUE(mf$converged)) warning("cell SCF not converged", call. = FALSE)
  en
}

free_energy <- function(atom, charge = 0L, spin = 0L, big = FALSE, basis = basis_name) {
  sym <- if (is.character(atom) && length(atom) == 1 && !grepl("\\s", atom)) atom else NULL
  geom <- if (!is.null(sym)) paste(sym, "0 0 0") else atom
  syms <- if (!is.null(sym)) sym else unique(gsub("\\s.*", "", trimws(strsplit(geom, ";")[[1]])))
  mol <- RPySCF::gto_M(atom = geom, basis = basis_for(syms, basis), pseudo = pseudo,
                       charge = as.integer(charge), spin = as.integer(spin), verbose = 0L)
  mf <- if (spin > 0) mol_dft$UKS(mol) else mol_dft$RKS(mol)
  if (big) mf <- mf$density_fit()
  mf$xc <- xc
  en <- mf$kernel()
  if (!isTRUE(mf$converged)) warning("free-species SCF not converged", call. = FALSE)
  en
}

units_per_cell <- function(m, unit) {
  n <- table(m$symbol)
  switch(unit, atom = nrow(m), NaCl = min(n[c("Na", "Cl")]), SiO2 = n[["Si"]],
         molecule = length(unique(m$molecule)))
}

rows <- list()
for (nm in todo) {
  s <- set[[nm]]
  if (is.null(s) || is.null(s$energy)) { message("skipped: ", nm); next }
  e <- s$energy
  t0 <- Sys.time()
  m <- e$cell()
  n_units <- units_per_cell(m, e$unit)
  ecell <- cell_energy(m, e)
  bas <- e$basis %||% basis_name
  eref <- switch(e$kind,
    cohesive = {
      cnt <- table(m$symbol)
      sum(vapply(names(cnt), function(x) cnt[[x]] * free_energy(x, spin = spin_free_atom[[x]], basis = bas), 0))
    },
    ionic = {
      cnt <- table(m$symbol)
      sum(vapply(names(cnt), function(x) cnt[[x]] * free_energy(x, charge = e$ions[[x]], basis = bas), 0))
    },
    molecular = {
      k <- m$molecule[1]
      mol <- m[m$molecule == k, ]
      n_units * free_energy(as_atom(mol, digits = 10), big = nrow(mol) > 6, basis = bas)
    })
  per_unit <- (eref - ecell) / n_units
  atoms_per_unit <- nrow(m) / n_units
  rows[[nm]] <- data.frame(
    name = nm, cod = s$cod, kind = e$kind, unit = e$unit, method = toupper(xc),
    basis = if ("Au" %in% m$symbol) "DZVP-MOLOPT-SR-GTH" else toupper(bas), pseudo = "GTH-PBE",
    integrals = toupper(e$df %||% "fft"),
    kmesh = paste(e$kmesh, collapse = "x"), smearing_Eh = e$smearing %||% NA_real_,
    atoms_in_cell = nrow(m), units_in_cell = n_units,
    E_cell_Eh = ecell, E_free_Eh = eref,
    energy_kJmol = per_unit * hartree_kj,
    energy_eV_per_atom = per_unit * hartree_ev / atoms_per_unit,
    time_s = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
    date = format(Sys.Date()),
    experiment = e$experiment %||% NA_real_,
    experiment_source = e$experiment_source %||% NA_character_)
  message(sprintf("%s: %.1f kJ/mol per %s (%.3f eV/atom), %.0f s", nm, rows[[nm]]$energy_kJmol,
                  e$unit, rows[[nm]]$energy_eV_per_atom, rows[[nm]]$time_s))
  new <- do.call(rbind, rows)
  all <- rbind(old[!old$name %in% new$name, , drop = FALSE], new)
  all <- all[order(match(all$name, names(set))), ]
  utils::write.csv(all, out, row.names = FALSE)
}
