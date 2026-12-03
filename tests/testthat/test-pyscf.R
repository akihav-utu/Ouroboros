make_water_rhf <- function() {
  mol <- RPySCF::gto_M(atom = as_atom(water()), basis = "sto-3g", verbose = 0)
  mf <- RPySCF::scf_RHF(mol)
  mf$kernel()
  mf
}

test_that("as_molecule() converts Mole and SCF objects", {
  skip_if_no_pyscf()
  mf <- make_water_rhf()
  m <- as_molecule(mf$mol)
  expect_equal(m$symbol, c("O", "H", "H"))
  expect_equal(m$y, water()$y, tolerance = 1e-6)
  expect_equal(as_molecule(mf)$z, water()$z, tolerance = 1e-6)
})

test_that("orbital_index() resolves HOMO/LUMO for RHF, UHF and ROHF", {
  skip_if_no_pyscf()
  mf <- make_water_rhf()
  expect_equal(orbital_index(mf, "HOMO"), 5L)
  expect_equal(orbital_index(mf, "LUMO"), 6L)
  expect_equal(orbital_index(mf, "homo - 1"), 4L)
  expect_equal(orbital_index(mf, 3), 3L)
  expect_error(orbital_index(mf, "HOMO-9"), "outside")
  expect_error(orbital_index(mf, "SOMO"), "name such as")
  oh <- RPySCF::gto_M(atom = "O 0 0 0; H 0 0 0.97", basis = "sto-3g", spin = 1,
                      verbose = 0)
  uf <- RPySCF::scf_UHF(oh)
  uf$kernel()
  expect_equal(orbital_index(uf, "HOMO"), 5L)
  expect_equal(orbital_index(uf, "HOMO", spin = "beta"), 4L)
  rf <- RPySCF::scf_ROHF(oh)
  rf$kernel()
  expect_equal(orbital_index(rf, "HOMO"), 5L)
  expect_equal(orbital_index(rf, "HOMO", spin = "beta"), 4L)
})

test_that("cubegen wrappers write cubes that read_cube() reads", {
  skip_if_no_pyscf()
  mf <- make_water_rhf()
  f <- tempfile(fileext = ".cube")
  cubegen_orbital(mf$mol, f, mf$mo_coeff[, 5], nx = 10, ny = 11, nz = 12)
  cb <- read_cube(f)
  expect_equal(cb$n, c(10L, 11L, 12L))
  expect_equal(cb$molecule$y, water()$y, tolerance = 1e-5)
  dm <- mf$make_rdm1()
  cubegen_density(mf, f, dm, nx = 10, ny = 10, nz = 10)
  expect_gt(min(read_cube(f)$data), -1e-8)
  expect_error(cubegen_density(mf$mol, f, array(0, c(2, 7, 7))), "spin")
})

test_that("addOrbital() and addDensity() add cube surfaces", {
  skip_if_no_pyscf()
  mf <- make_water_rhf()
  w <- NGLVieweR_mole(mf) |>
    addOrbital(mf, "LUMO", nx = 10, ny = 10, nz = 10) |>
    addDensity(mf, nx = 10, ny = 10, nz = 10)
  acts <- w$x$ouroboros$actions
  expect_equal(vapply(acts, `[[`, "", "type"), c("volume", "volume"))
  expect_equal(vapply(acts, `[[`, "", "name"), c("LUMO", "density"))
  expect_length(acts[[1]]$representations, 2)
  expect_length(acts[[2]]$representations, 1)
  expect_error(addDensity(w, mf, type = "spin"), "alpha and beta")
  expect_error(addOrbital(w, mf$mol, "HOMO"), "mo_coeff")
  oh <- RPySCF::gto_M(atom = "O 0 0 0; H 0 0 0.97", basis = "sto-3g", spin = 1,
                      verbose = 0)
  uf <- RPySCF::scf_UHF(oh)
  uf$kernel()
  u <- NGLVieweR_mole(uf) |>
    addDensity(uf, type = "spin", nx = 10, ny = 10, nz = 10) |>
    addOrbital(uf, "HOMO", spin = "beta", nx = 10, ny = 10, nz = 10)
  ua <- u$x$ouroboros$actions
  expect_length(ua, 2)
  expect_equal(ua[[1]]$representations[[1]]$param$isolevel, 0.005)
})

test_that("orbital_cube() and cube arithmetic give orbital densities", {
  skip_if_no_pyscf()
  mf <- make_water_rhf()
  h <- orbital_cube(mf, "HOMO", nx = 12, ny = 12, nz = 12)
  expect_lt(Ouroboros:::.edge_max(h), 0.05)
  small <- orbital_cube(mf, "LUMO", nx = 12, ny = 12, nz = 12, margin = 0.5)
  expect_warning(addCube(NGLVieweR_mole(mf), small, isolevel = 0.05), "margin")
  expect_s3_class(h, "ouroboros_cube")
  sq <- h * h
  expect_gte(min(sq$data), 0)
})

test_that("atomic_charges() and spin_populations()", {
  skip_if_no_pyscf()
  mf <- make_water_rhf()
  q <- atomic_charges(mf)
  expect_named(q, c("O", "H", "H"))
  expect_equal(sum(q), 0, tolerance = 1e-8)
  expect_lt(q[["O"]], 0)
  qm <- atomic_charges(mf, "meta_lowdin")
  expect_equal(sum(qm), 0, tolerance = 1e-8)
  expect_error(spin_populations(mf), "open-shell")
  oh <- RPySCF::gto_M(atom = "O 0 0 0; H 0 0 0.97", basis = "sto-3g", spin = 1,
                      verbose = 0)
  uf <- RPySCF::scf_UHF(oh)
  uf$kernel()
  sp <- spin_populations(uf)
  expect_equal(sum(sp), 1, tolerance = 1e-6)
  expect_gt(sp[["O"]], 0.9)
})

test_that("addMep() writes density and potential cubes and a domain", {
  skip_if_no_pyscf()
  mf <- make_water_rhf()
  w <- NGLVieweR_mole(mf) |> addMep(mf, nx = 16, ny = 16, nz = 16)
  a <- w$x$ouroboros$actions[[1]]
  expect_equal(a$type, "mep")
  d <- attr(w, "mep_domain")
  expect_equal(d[1], -d[2])
  expect_gt(d[2], 0)
  expect_equal(as.numeric(a$param$colorDomain), d)
  expect_equal(a$param$isolevel, 0.002)
  expect_equal(a$param$opacity, 0.7)
  expect_true(w$x$ouroboros$view$autoView)
})

test_that("molden_load() results work like mean-field objects", {
  skip_if_no_pyscf()
  mf <- make_water_rhf()
  f <- tempfile(fileext = ".molden")
  molden_from_scf(mf, f)
  ml <- molden_load(f)
  expect_s3_class(ml, "pyscf_molden")
  expect_equal(orbital_index(ml, "HOMO"), 5L)
  expect_equal(as_molecule(f)$symbol, c("O", "H", "H"))
  expect_equal(as_molecule(f)$y, water()$y, tolerance = 1e-4)
  expect_equal(mo_table(ml)$energy, mo_table(mf)$energy, tolerance = 1e-5)
  w <- NGLVieweR_mole(ml) |> addDensity(ml, nx = 8, ny = 8, nz = 8)
  expect_length(w$x$ouroboros$actions, 1)
  dm <- Ouroboros:::.make_rdm1(ml)
  expect_equal(sum(diag(dm %*% mf$get_ovlp())), 10, tolerance = 1e-5)
})

test_that("mo_table() labels orbitals for RHF and UHF", {
  skip_if_no_pyscf()
  mf <- make_water_rhf()
  t1 <- mo_table(mf)
  expect_equal(t1$label[5:6], c("HOMO", "LUMO"))
  expect_equal(unique(t1$spin), "both")
  expect_equal(t1$energy_ev, t1$energy * Ouroboros:::.HARTREE2EV)
  oh <- RPySCF::gto_M(atom = "O 0 0 0; H 0 0 0.97", basis = "sto-3g", spin = 1,
                      verbose = 0)
  uf <- RPySCF::scf_UHF(oh)
  uf$kernel()
  t2 <- mo_table(uf)
  expect_equal(table(t2$spin)[["alpha"]], 6L)
  expect_equal(t2$label[t2$spin == "beta" & t2$orbital == 4], "HOMO")
})

test_that("scf_history() records the SCF cycles", {
  skip_if_no_pyscf()
  mol <- RPySCF::gto_M(atom = as_atom(water()), basis = "sto-3g", verbose = 0)
  mf <- RPySCF::scf_RHF(mol)
  h <- scf_history(mf)
  expect_true(attr(h, "converged"))
  expect_gt(nrow(h), 2)
  expect_equal(tail(h$e_tot, 1), attr(h, "e_tot"), tolerance = 1e-8)
  expect_null(mf$callback)
})

test_that("harmonic_analysis() and addNormalMode()", {
  skip_if_no_pyscf()
  mf <- make_water_rhf()
  ha <- harmonic_analysis(mf)
  expect_length(ha$freq_wavenumber, 3)
  expect_equal(dim(ha$norm_mode), c(3L, 3L, 3L))
  expect_true(all(diff(ha$freq_wavenumber) > 0))
  w <- NGLVieweR_mole(mf, representation = NULL) |>
    addNormalMode(mf, ha, mode = 1, nframes = 6)
  expect_equal(attr(w, "frequency"), ha$freq_wavenumber[1])
  expect_equal(w$x$ouroboros$actions[[1]]$nframes, 6)
  expect_error(addNormalMode(w, mf, ha, mode = 4), "1 to 3")
})

test_that("geomopt_trajectory() explains how to install geomeTRIC", {
  skip_if_no_pyscf()
  local_mocked_bindings(.has_geometric = function() FALSE)
  mol <- RPySCF::gto_M(atom = "H 0 0 0; H 0 0 0.8", basis = "sto-3g", verbose = 0)
  expect_error(geomopt_trajectory(RPySCF::scf_RHF(mol)), "py_require\\(\"geometric\"\\)")
  expect_error(geomopt_trajectory(RPySCF::scf_RHF(mol)), "pip install geometric")
})

test_that("geomopt_trajectory() records the optimisation", {
  skip_if_no_pyscf()
  skip_if_not(reticulate::py_module_available("geometric"), "geomeTRIC not installed")
  mol <- RPySCF::gto_M(atom = "O 0 0 0; H 0 0.8 -0.5; H 0 -0.8 -0.5",
                       basis = "sto-3g", verbose = 0)
  op <- geomopt_trajectory(RPySCF::scf_RHF(mol))
  expect_gt(length(op$frames), 2)
  expect_length(op$energy, length(op$frames))
  expect_lt(tail(op$energy, 1), op$energy[1])
  expect_match(op$log, "geomeTRIC")
  expect_length(NGLVieweR_mole(op$frames[[1]]) |> addTrajectory(op) |>
                  (\(w) w$x$ouroboros$actions)(), 1)
})

test_that("td_spectrum() broadens TDA transitions", {
  skip_if_no_pyscf()
  mf <- make_water_rhf()
  td <- RPySCF::pyscf_import("tddft")$TDA(mf)
  td$nstates <- 3L
  td$kernel()
  sp <- td_spectrum(td, fwhm = 0.5)
  expect_s3_class(sp, "td_spectrum")
  expect_equal(nrow(sp$sticks), 3)
  expect_equal(sp$sticks$energy_ev, as.vector(td$e) * Ouroboros:::.HARTREE2EV)
  expect_equal(max(sp$spectrum$intensity), max(sp$sticks$f), tolerance = 0.1)
})

test_that("the orbital gadget app is built from the mean-field result", {
  skip_if_no_pyscf()
  skip_if_not_installed("shiny")
  mf <- make_water_rhf()
  app <- Ouroboros:::.orbital_app(mf, n = 1, nx = 8)
  expect_equal(unname(app$choices),
               c("both:7", "both:6", "both:5", "both:4"))
  expect_match(names(app$choices)[3], "^HOMO \\(5, ")
  expect_s3_class(app$cube_for("both:5"), "ouroboros_cube")
  shiny::testServer(app$server, {
    session$setInputs(orbital = "both:5", isolevel = 0.05,
                      representation = "licorice")
    w <- output$viewer
    expect_match(w, "orbital")
  })
})

test_that("molden_from_scf() writes a molden file", {
  skip_if_no_pyscf()
  mf <- make_water_rhf()
  f <- tempfile(fileext = ".molden")
  molden_from_scf(mf, f)
  expect_equal(readLines(f, 1), "[Molden Format]")
})

test_that("excitation_table() labels states by symmetry and valence weight", {
  skip_if_no_pyscf()
  hch <- 116.3 * pi / 180
  y <- 1.101 * sin(hch / 2); z <- -1.101 * cos(hch / 2)
  mol <- RPySCF::pyscf_M(atom = sprintf("C 0 0 0; O 0 0 1.205; H 0 %.6f %.6f; H 0 %.6f %.6f",
                                        y, z, -y, z), basis = "aug-cc-pvdz", symmetry = TRUE,
                         verbose = 0L)
  mf <- RPySCF::scf_RHF(mol)
  mf$kernel()
  td <- mf$TDA()
  td$nstates <- 4L
  td$kernel()
  tb <- excitation_table(td)
  expect_equal(nrow(tb), 4)
  expect_named(tb, c("state", "spin", "energy_Eh", "energy_ev", "f", "symmetry", "from", "to",
                     "from_irrep", "to_irrep", "weight", "valence_weight"))
  # the lowest singlet is the dark A2 n -> pi* state, a valence excitation
  expect_equal(tb$symmetry[1], "A2")
  expect_equal(c(tb$from_irrep[1], tb$to_irrep[1]), c("B2", "B1"))
  expect_lt(tb$f[1], 1e-8)
  expect_gt(tb$valence_weight[1], 0.8)
  # the next states are diffuse Rydberg states
  expect_true(any(tb$valence_weight[-1] < 0.3))
  expect_true(all(tb$weight > 0 & tb$weight <= 1))
  td3 <- mf$TDA()
  td3$singlet <- FALSE
  td3$nstates <- 4L
  td3$kernel()
  t3 <- excitation_table(td3)
  expect_true(all(t3$spin == "triplet") && all(is.na(t3$f)))
  # the A2 n -> pi* triplet lies below its singlet
  expect_lt(min(t3$energy_Eh[t3$symmetry == "A2"]), tb$energy_Eh[1])
})

test_that("plot_spectrum() draws several spectra with reference lines", {
  a <- td_spectrum(data.frame(energy = c(0.15, 0.25), f = c(0.01, 0.1)), fwhm = 0.3)
  b <- td_spectrum(data.frame(energy = c(0.16, 0.27), f = c(0.02, 0.08)), fwhm = 0.3)
  p1 <- plot_spectrum(a)
  expect_s3_class(p1, "ggplot")
  p <- plot_spectrum(list(A = a, B = b), colors = c(A = "red", B = "blue"),
                     reference = data.frame(value = 4.5, label = "ref"))
  d <- ggplot2::layer_data(p, 3)                           # the curves
  expect_equal(length(unique(d$colour)), 2)
  expect_equal(ggplot2::layer_data(p, 1)$xintercept, 4.5)
  expect_error(plot_spectrum(list(1)), "td_spectrum")
  # sticks outside the range of the broadened curve are left out
  c3 <- td_spectrum(data.frame(energy = c(0.15, 0.25, 0.6), f = c(0.01, 0.1, 0.2)), fwhm = 0.3,
                    range = c(3, 8))
  expect_equal(nrow(ggplot2::layer_data(plot_spectrum(list(A = c3, B = c3)), 1)), 4)
  skip_if_not_installed("plotly")
  expect_s3_class(plot_spectrum(list(A = a, B = b), interactive = TRUE), "plotly")
})
