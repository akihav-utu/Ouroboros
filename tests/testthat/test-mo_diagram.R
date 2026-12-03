# plot_mo_diagram() and its helpers

test_that("orbital and formula labels become plotmath and HTML", {
  expect_equal(Ouroboros:::.mo_orbital_label(c("1b1", "2a1", "2s", "2p")),
               c("1*b[1]", "2*a[1]", "2*s", "2*p"))
  expect_equal(Ouroboros:::.mo_orbital_label("1\u03c3g"), "1*sigma[g]")
  expect_equal(Ouroboros:::.mo_orbital_label("1b1", html = TRUE), "1b<sub>1</sub>")
  expect_equal(Ouroboros:::.mo_formula_label("H2O"), "H[2]*O")
  expect_equal(Ouroboros:::.mo_formula_label("O2 \u03b1"), "O[2]~alpha")
  expect_equal(Ouroboros:::.mo_formula_label("H2O", html = TRUE), "H<sub>2</sub>O")
})

test_that("label spreading keeps order and minimum distance", {
  y <- c(0, 0.01, 0.02, 1)
  z <- Ouroboros:::.mo_spread(y, 0.1)
  expect_equal(order(z), order(y))
  expect_true(all(diff(sort(z)) >= 0.1 - 1e-9))
  expect_equal(z[4], 1)
})

test_that("water RHF/STO-3G gives the textbook diagram", {
  skip_if_no_pyscf()
  skip_if_not_installed("ggplot2")
  mol <- RPySCF::gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
                       basis = "sto-3g", symmetry = TRUE, verbose = 0)
  mf <- RPySCF::scf_RHF(mol)
  invisible(mf$kernel())
  p <- plot_mo_diagram(mf, fragments = list(O = 1, H2 = 2:3), unit = "Hartree",
                       annotate = TRUE)
  expect_s3_class(p, "ggplot")
  lev <- attr(p, "levels")
  m <- lev[lev$column == "H2O", ]
  expect_equal(m$label, c("2a1", "1b2", "3a1", "1b1", "4a1", "2b2"))   # valence set
  expect_equal(m$occupation, c(2, 2, 2, 2, 0, 0))
  expect_equal(sum(lev$column == "O" & lev$label == "2p"), 3)           # degenerate 2p
  o2p <- lev$energy[lev$column == "O" & lev$label == "2p"]
  expect_lt(diff(range(o2p)), 1e-6)
  expect_lt(abs(m$overlap_population[m$label == "1b1"]), 1e-8)         # lone pair
  expect_gt(m$overlap_population[m$label == "1b2"], 0.1)                # bonding
  expect_lt(m$overlap_population[m$label == "2b2"], -0.1)               # antibonding
  # fragment-orbital shares of every molecular orbital add up to 1
  frs <- lapply(list(1, 2:3), function(a) Ouroboros:::.mo_fragment_orbitals(mol, a, "f"))
  P <- Ouroboros:::.mo_fragment_populations(mol, mf$mo_coeff, frs, list(1, 2:3))
  expect_equal(unname(colSums(P[[1]]) + colSums(P[[2]])), rep(1, mol$nao), tolerance = 1e-8)
  # the free O atom: spherically averaged, 2p degenerate, H 1s at -0.4666 Eh
  hy <- RPySCF::gto_M(atom = "H 0 0 0", basis = "sto-3g", spin = 1, verbose = 0)
  expect_equal(Ouroboros:::.mo_spherical_atom(hy)$e[1], -0.46658, tolerance = 1e-4)
})

test_that("valence virtuals skip diffuse orbitals", {
  skip_if_no_pyscf()
  mol <- RPySCF::gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
                       basis = "aug-cc-pvdz", symmetry = TRUE, verbose = 0)
  mf <- RPySCF::scf_RHF(mol)
  invisible(mf$kernel())
  v <- Ouroboros:::.mo_valence_flags(mol, mf$mo_coeff, mf$mo_energy, mf$mo_occ, new.env())
  expect_equal(sum(v), 7)                         # 5 occupied + 2 valence virtuals
  lumo <- which(as.vector(mf$mo_occ) == 0)[1]
  expect_false(v[lumo])                           # the diffuse LUMO is not valence
})

test_that("open shells: ROHF with fragments, UHF in alpha and beta columns", {
  skip_if_no_pyscf()
  skip_if_not_installed("ggplot2")
  o2 <- RPySCF::gto_M(atom = "O 0 0 0; O 0 0 1.2075", basis = "sto-3g", spin = 2,
                      symmetry = TRUE, verbose = 0)
  scf <- RPySCF::pyscf_import("scf")
  ro <- scf$ROHF(o2)
  invisible(ro$kernel())
  lev <- attr(plot_mo_diagram(ro, fragments = list(O = 1, O = 2)), "levels")
  m <- lev[lev$column == "O2", ]
  expect_equal(sum(m$occupation == 1), 2)         # two unpaired electrons in 1pi_g
  u <- scf$UHF(o2)
  invisible(u$kernel())
  lu <- attr(plot_mo_diagram(u), "levels")
  expect_setequal(unique(lu$column), c("O2 \u03b1", "O2 \u03b2"))
  expect_s3_class(ggplot2::ggplot_build(plot_mo_diagram(u)), "ggplot_built")
  expect_error(plot_mo_diagram(u, fragments = list(O = 1, O = 2)), "ROHF")
})

test_that("interactive = TRUE returns a plotly widget", {
  skip_if_no_pyscf()
  skip_if_not_installed("plotly")
  mol <- RPySCF::gto_M(atom = "H 0 0 0; H 0 0 0.74", basis = "sto-3g", verbose = 0)
  mf <- RPySCF::scf_RHF(mol)
  invisible(mf$kernel())
  w <- plot_mo_diagram(mf, fragments = list(H = 1, H = 2), interactive = TRUE)
  expect_s3_class(w, "plotly")
  op <- options(Ouroboros.interactive = TRUE)
  on.exit(options(op))
  expect_s3_class(plot_mo_diagram(mf), "plotly")
})

test_that("column titles become plotmath with Greek spin labels", {
  expect_equal(.mo_formula_label(c("H2O", "O2 \u03b1", "O2 \u03b2")),
               c("H[2]*O", "O[2]~alpha", "O[2]~beta"))
  expect_equal(.mo_formula_label("O2 \u03b1", html = TRUE), "O<sub>2</sub> \u03b1")
})
