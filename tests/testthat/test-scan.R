# plot_scan(), diatomic_constants(), cbs_extrapolate(), internal_coordinates(),
# density_points(), the new arguments of plot_method_comparison() and
# plot_spectrum()

morse <- function(R, De = 0.17, a = 1.9, Re = 0.74, E0 = -1.17)
  De * (1 - exp(-a * (R - Re)))^2 + E0

test_that("diatomic_constants() recovers R_e, D_e and omega_e of a Morse curve", {
  R <- seq(0.5, 1.2, by = 0.02)
  E <- morse(R)
  m <- c(1.00782503, 1.00782503)
  k <- diatomic_constants(R, E, masses = m, E_inf = -1.17 + 0.17)
  expect_equal(k[["R_e"]], 0.74, tolerance = 1e-4)
  expect_equal(k[["E_min"]], -1.17, tolerance = 1e-7)
  expect_equal(k[["D_e"]], 0.17, tolerance = 1e-6)
  k_exact <- 2 * 0.17 * (1.9 * 0.52917721092)^2          # Hartree / Bohr^2
  mu <- prod(m) / sum(m) * 1822.888486
  expect_equal(k[["omega_e"]], sqrt(k_exact / mu) * 219474.6313705, tolerance = 2e-3)
  kp <- diatomic_constants(R, E, masses = m, fit = "polynomial")
  expect_equal(kp[["R_e"]], 0.74, tolerance = 1e-4)
  expect_named(diatomic_constants(R, E), c("R_e", "E_min"))
  expect_error(diatomic_constants(R[R < 0.7], E[R < 0.7]), "not bracketed")
})

test_that("cbs_extrapolate() follows the two- and three-point formulas", {
  # E(X) = E_CBS + A X^-3 exactly
  e <- -0.3 + 0.5 * c(3, 4)^-3
  expect_equal(cbs_extrapolate(e, X = c(3, 4)), -0.3)
  # E(X) = E_CBS + B exp(-c X) exactly
  h <- -76.07 + 0.2 * exp(-1.4 * (3:5))
  expect_equal(cbs_extrapolate(h, X = 3:5, type = "hf"), -76.07)
  m <- rbind(a = e, b = 2 * e)
  expect_equal(cbs_extrapolate(m, X = c(3, 4)), c(a = -0.3, b = -0.6))
  expect_error(cbs_extrapolate(h, X = c(2, 4, 5), type = "hf"), "consecutive")
})

test_that("internal_coordinates() gives bond lengths, angles and dihedrals", {
  w <- water()
  v <- internal_coordinates(w, bonds = list(r1 = c(1, 2), c(1, 3)), angles = list(c(2, 1, 3)))
  expect_named(v, c("r1", "r1-3", "a2-1-3"))
  expect_equal(v[["r1"]], sqrt(0.7572^2 + 0.5865^2))
  expect_equal(v[["a2-1-3"]], 104.52, tolerance = 1e-3)
  h2o2 <- molecule(c("H", "O", "O", "H"), c(1, 0, 0, 0), c(0, 0, 0, 1),
                   c(0, 0, 1.4, 1.4))
  expect_equal(abs(internal_coordinates(h2o2, dihedrals = rbind(t = c(1, 2, 3, 4)))[["t"]]), 90)
  tr <- internal_coordinates(list(frames = list(w, w)), bonds = rbind(oh = c(1, 2)))
  expect_s3_class(tr, "data.frame")
  expect_equal(tr$step, 1:2)
  expect_error(internal_coordinates(w, bonds = list(c(1, 5))), "between 1 and 3")
  expect_error(internal_coordinates(w, angles = list(c(1, 2))), "3 atoms")
})

test_that("plot_scan() draws curves, a difference panel, limits and minima", {
  skip_if_not_installed("ggplot2")
  R <- seq(0.5, 3, by = 0.05)
  s <- data.frame(R = R, FCI = morse(R), RHF = morse(R, De = 0.3, a = 1.5) + 0.03)
  p <- plot_scan(s, reference = "FCI", limits = c("2 E(H)" = -1.0), minima = TRUE,
                 linetypes = c(FCI = "dotted", RHF = "solid"))
  expect_s3_class(p, "ggplot")
  d <- ggplot2::ggplot_build(p)
  expect_equal(length(unique(d$layout$layout$PANEL)), 2)
  layers <- vapply(p$layers, function(l) class(l$geom)[1], "")
  expect_true(all(c("GeomLine", "GeomHline", "GeomPoint", "GeomText") %in% layers))
  p1 <- plot_scan(s, methods = c("full CI" = "FCI"), range = c(-1.2, -1.05))
  expect_true(all(p1$data$value <= -1.05))
  expect_equal(levels(p1$data$method), "full CI")
  expect_error(plot_scan(s, reference = "CCSD"), "one of the methods")
  skip_if_not_installed("plotly")
  expect_s3_class(plot_scan(s, reference = "FCI", interactive = TRUE), "plotly")
})

test_that("plot_method_comparison() takes log x, labels, shapes, line types and marks", {
  skip_if_not_installed("ggplot2")
  d <- data.frame(n = c(7, 13, 24, 41, 58, 115), error = c(80, 30, 9, 2, 1.9, 0.4),
                  basis = c("sto-3g", "3-21g", "6-31g*", "cc-pvdz", "def2-svp", "cc-pvtz"),
                  family = c("Pople", "Pople", "Pople", "Dunning", "def2", "Dunning"))
  p <- plot_method_comparison(d, x = "n", y = "error", colour = "family", label = "basis",
                              shape = "family", x_log = TRUE, y_log = TRUE, lines = FALSE,
                              marks = data.frame(x = 41, y = 2, label = "chosen"))
  expect_s3_class(p, "ggplot")
  b <- ggplot2::ggplot_build(p)
  txt <- b$data[[which(vapply(p$layers, function(l) inherits(l$geom, "GeomText"), NA))]]
  expect_equal(nrow(txt), 6)
  expect_true(any(vapply(p$scales$scales, function(s) "x" %in% s$aesthetics &&
                           inherits(s, "ScaleContinuousPosition") &&
                           identical(s$trans$name %||% s$transformation$name, "log-10"), NA)))
  expect_message(plot_method_comparison(rbind(d, transform(d[1, ], n = 0)), x = "n",
                                        y = "error", x_log = TRUE), "dropped")
  # labels of crowded points are spread apart
  y <- Ouroboros:::.label_positions(c(40, 41, 42), c(2, 2.01, 2.02), x_log = TRUE, y_log = TRUE)
  expect_true(all(diff(log10(y)) > 0.04))
})

test_that("plot_spectrum() draws bands, states, labelled references and a wavelength axis", {
  skip_if_not_installed("ggplot2")
  a <- td_spectrum(data.frame(energy = c(0.15, 0.25), f = c(0.01, 0.1)), fwhm = 0.3)
  b <- td_spectrum(data.frame(energy = c(0.16, 0.27), f = c(0.02, 0.08)), fwhm = 0.3)
  expect_true("energy" %in% names(a$spectrum))
  ref <- data.frame(value = c(0.2, 0.4), label = c("obs", "IE"), linetype = c("dotted", "dashed"))
  p <- plot_spectrum(list(A = a, B = b), colors = c(A = "red", B = "blue"), unit = "Eh",
                     reference = ref, states = data.frame(value = c(0.17, 0.26), series = "EOM"),
                     bands = data.frame(from = 0.12, to = 0.14, label = "weak band"),
                     wavelength_axis = TRUE)
  expect_s3_class(p, "ggplot")
  expect_equal(p$labels$x, "Excitation energy (Eh)")
  expect_no_error(ggplot2::ggplot_build(p))
  skip_if_not_installed("plotly")
  w <- plot_spectrum(list(A = a, B = b), unit = "Eh", wavelength_axis = TRUE, interactive = TRUE)
  expect_s3_class(w, "plotly")
  lay <- plotly::plotly_build(w)$x$layout
  expect_equal(lay$xaxis2$side, "top")
})

test_that("density_points() integrates to the number of electrons", {
  skip_if_no_pyscf()
  mol <- RPySCF::gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
                       basis = "sto-3g", verbose = 0L)
  mf <- RPySCF::scf_RHF(mol); invisible(mf$kernel())
  g <- density_points(mf, grid_level = 3)
  expect_named(g, c("x", "y", "z", "weight", "density"))
  expect_equal(sum(g$weight * g$density), 10, tolerance = 1e-3)
  r <- density_points(mf, data.frame(x = 0, y = 0, z = c(0.1173, 3)))
  expect_length(r, 2)
  expect_gt(r[1], 100 * r[2])
  expect_equal(density_points(mf, g[1:5, ], spin = "alpha"), g$density[1:5] / 2)
  expect_equal(density_points(mf, g[1:5, ], spin = "spin"), rep(0, 5))
  o2 <- RPySCF::gto_M(atom = "O 0 0 0; O 0 0 1.21", basis = "sto-3g", spin = 2L, verbose = 0L)
  u <- RPySCF::scf_UHF(o2); invisible(u$kernel())
  gs <- density_points(u, spin = "spin", grid_level = 3)
  expect_equal(sum(gs$weight * gs$density), 2, tolerance = 1e-3)
})
