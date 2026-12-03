sticks <- data.frame(mode = 1:3, wavenumber = c(1650, 3800, 3900), symmetry = c("a1", "a1", "b2"),
                     ir_intensity = c(100, 10, 60), raman_activity = c(5, 120, 40))

test_that("vib_spectrum() broadens the sticks with peak height = intensity", {
  ir <- vib_spectrum(sticks, "IR", fwhm = 10, range = c(1600, 1700), npoints = 1001)
  expect_s3_class(ir, "vib_spectrum")
  expect_equal(max(ir$spectrum$intensity), 100, tolerance = 1e-3)
  expect_equal(ir$spectrum$wavenumber[which.max(ir$spectrum$intensity)], 1650)
  # Lorentzian: half height at +- fwhm/2 (the far sticks add almost nothing)
  i <- which(ir$spectrum$wavenumber == 1655)
  expect_equal(ir$spectrum$intensity[i], 50, tolerance = 1e-3)
  g <- vib_spectrum(sticks, "Raman", shape = "gaussian", scale = 0.9)
  expect_equal(g$sticks$wavenumber, 0.9 * sticks$wavenumber)
  expect_error(vib_spectrum(sticks[c("wavenumber")], "IR"), "ir_intensity")
})

test_that("plot_vib_spectrum() draws one or two panels", {
  skip_if_not_installed("ggplot2")
  sp <- list(IR = vib_spectrum(sticks, "IR"), Raman = vib_spectrum(sticks, "Raman"))
  p <- plot_vib_spectrum(sp)
  expect_s3_class(p, "ggplot")
  expect_s3_class(p$facet, "FacetGrid")
  expect_s3_class(plot_vib_spectrum(sp$IR, reverse = TRUE), "ggplot")
  expect_error(plot_vib_spectrum(list(1)), "vib_spectrum")
  skip_if_not_installed("plotly")
  expect_equal(p$labels$x, "Wavenumber (cm\u207b\u00b9)")
  expect_equal(p$scales$get_scales("x")$breaks, seq(0, 4000, 500))
  expect_equal(plot_vib_spectrum(sp$IR)$labels$y, "km/mol")
  skip_if_not_installed("plotly")
  w <- plotly::plotly_build(plot_vib_spectrum(sp, interactive = TRUE, breaks = 1000))$x$layout
  expect_equal(w$xaxis$title$text, "Wavenumber (cm\u207b\u00b9)")
  expect_equal(c(w$yaxis$title$text, w$yaxis2$title$text),
               c("km/mol", "\u00c5\u2074/amu"))
  ann <- vapply(w$annotations, function(a) a$text, "")
  expect_true(all(c("<b>IR intensity</b>", "<b>Raman activity</b>") %in% ann))
  expect_equal(c(w$xaxis$dtick, w$xaxis$minor$dtick), c(1000, 100))
  r <- plotly::plotly_build(plot_vib_spectrum(sp$IR, reverse = TRUE, interactive = TRUE))
  expect_equal(r$x$layout$xaxis$autorange, "reversed")
})

test_that("normal_mode_gallery() builds a gallery from given modes", {
  water <- molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
                    c(0.1173, -0.4692, -0.4692))
  nm <- array(0, c(2, 3, 3))
  nm[1, , ] <- rbind(c(0, 0, -0.07), c(0, 0.42, 0.56), c(0, -0.42, 0.56))
  nm[2, , ] <- rbind(c(0, 0, 0.05), c(0, 0.58, -0.40), c(0, -0.58, -0.40))
  modes <- list(freq_wavenumber = c(1600, 3650), norm_mode = nm)
  g <- normal_mode_gallery(water, modes, captions = c("bend", "stretch"))
  expect_s3_class(g, "shiny.tag.list")
  expect_error(normal_mode_gallery(water, modes, captions = "one"), "one entry per mode")
  # every picture has the molecule's view: planar -> three-quarter tilted by 40
  gal <- Filter(function(a) identical(a$type, "gallery"), g[[1]]$x$ouroboros$actions)[[1]]
  angle <- vapply(gal$items, function(it) {
    B <- matrix(it$basis, 4)[1:3, 1:3]
    n <- as.vector(c(1, 0, 0) %*% B)             # water lies in the yz plane
    acos(abs(n[3])) * 180 / pi
  }, 0)
  expect_equal(angle, c(40, 40), tolerance = 1e-6)
  expect_true(all(vapply(gal$items, function(it) length(it$fit$points) > 0, NA)))
  g25 <- normal_mode_gallery(water, modes, tilt = 25)
  gal <- Filter(function(a) identical(a$type, "gallery"), g25[[1]]$x$ouroboros$actions)[[1]]
  n <- as.vector(c(1, 0, 0) %*% matrix(gal$items[[1]]$basis, 4)[1:3, 1:3])
  expect_equal(acos(abs(n[3])) * 180 / pi, 25, tolerance = 1e-6)
  expect_error(normal_mode_gallery(water), "harmonic_analysis")
})

test_that("CPHF polarisability equals the finite-field one; water intensities", {
  skip_if_no_pyscf()
  mol <- RPySCF::gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
                       basis = "6-31g", verbose = 0L)
  mf <- RPySCF::scf_RHF(mol)
  mf$conv_tol <- 1e-11
  mf$kernel()
  a <- Ouroboros:::.polarizability(mf)
  expect_equal(a, t(a), tolerance = 1e-8)
  r <- reticulate::py_to_r(mol$intor("int1e_r"))
  h0 <- reticulate::py_to_r(mf$get_hcore())
  mu <- function(F) {
    f <- RPySCF::scf_RHF(mol)
    f$conv_tol <- 1e-12
    h <- h0 + F * r[3, , ]
    f$get_hcore <- function(...) h
    f$kernel(dm0 = mf$make_rdm1())
    reticulate::py_to_r(f$dip_moment(unit = "AU", verbose = 0L))[3]
  }
  expect_equal(a[3, 3], (mu(1e-3) - mu(-1e-3)) / 2e-3, tolerance = 1e-4)
  v <- vibrational_intensities(mf)
  expect_s3_class(v, "vib_intensities")
  expect_equal(nrow(v), 3)
  expect_true(all(v$ir_intensity > 1))
  expect_equal(v$depolarization[3], 0.75, tolerance = 1e-3)   # b2: not totally symmetric
  expect_error(vibrational_intensities(RPySCF::scf_RHF(mol)), "converged closed-shell")
  uhf <- RPySCF::scf_UHF(mol)
  uhf$kernel()
  expect_error(vibrational_intensities(uhf), "closed-shell")
})
