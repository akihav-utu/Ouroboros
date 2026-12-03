test_that("radial functions are normalised", {
  r_int <- function(f) stats::integrate(function(r) radial_values(f, r)^2 * r^2, 0, Inf)$value
  expect_equal(r_int(sto_function(1.3, n = 1)), 1, tolerance = 1e-8)
  expect_equal(r_int(sto_function(0.7, n = 2)), 1, tolerance = 1e-8)
  expect_equal(r_int(gto_function(c(2, 0.3), c(0.4, 0.7))), 1, tolerance = 1e-8)
  expect_equal(r_int(gto_function(c(1.1, 0.2), c(0.5, 0.6), l = 1)), 1, tolerance = 1e-8)
  expect_equal(radial_values(sto_function(1), 0), 2)
  g <- gto_function(c(2, 0.3), c(0.4, 0.7))
  expect_equal(rowSums(radial_values(g, c(0, 1, 2), primitives = TRUE)), radial_values(g, c(0, 1, 2)))
})

test_that("sto_fit reproduces the published STO-3G sets (Hehre, Stewart, Pople 1969)", {
  f <- sto_fit(3)
  expect_equal(f$exponents, c(2.227660, 0.405771, 0.109818), tolerance = 1e-5)
  expect_equal(unname(f$coefficients[, 1]), c(0.154329, 0.535328, 0.444635), tolerance = 1e-5)
  sp <- sto_fit(3, n = 2, l = c(0, 1))
  expect_equal(sp$exponents, c(0.994203, 0.231031, 0.0751386), tolerance = 1e-5)
  expect_equal(unname(sp$coefficients[, "2s"]), c(-0.0999672, 0.399513, 0.700115), tolerance = 1e-5)
  expect_equal(unname(sp$coefficients[, "2p"]), c(0.155916, 0.607684, 0.391957), tolerance = 1e-5)
  expect_equal(sto_fit(1)$exponents, 0.270950, tolerance = 1e-5)
  # zeta scaling: exponents times zeta^2, same coefficients
  expect_equal(sto_fit(3, zeta = 1.24)$exponents, f$exponents * 1.24^2, tolerance = 1e-6)
  expect_equal(unname(f$error), 2 - 2 * unname(f$overlap))
  expect_true(f$error < sto_fit(2)$error)
  expect_identical(f$basis[[1]][[1]], 0L)
  expect_null(names(f$basis[[1]][[2]]))
})

test_that("plot_radial_functions returns ggplot objects", {
  skip_if_not_installed("ggplot2")
  fits <- list(sto_fit(1), sto_fit(2))
  for (q in c("radial", "density", "difference")) {
    expect_s3_class(plot_radial_functions(fits, quantity = q, interactive = FALSE), "ggplot")
  }
  expect_s3_class(plot_radial_functions(fits, log = TRUE, primitives = TRUE, unit = "angstrom",
                                        interactive = FALSE), "ggplot")
  expect_error(plot_radial_functions(list(1, 2)), "radial functions")
})

test_that("basis_table reads PySCF basis sets", {
  skip_if_not(reticulate::py_module_available("pyscf"), "PySCF not available")
  tb <- basis_table("sto-3g", "O")
  expect_equal(unique(tb$func), c("s1", "s2", "p1"))
  expect_equal(nrow(tb), 9)
  expect_equal(tb$exponent[1], 130.70932, tolerance = 1e-6)
  # general contraction: cc-pVDZ O has 3 s, 2 p and 1 d function
  cc <- basis_table("cc-pvdz", "O")
  expect_equal(as.vector(table(cc$l[!duplicated(cc$shell)])), c(3, 2, 1))
  expect_error(gto_function(tb), "several functions")
  g <- gto_function(tb, func = "p1")
  expect_equal(g$l, 1L)
})

test_that("basis_summary gives the usual notation", {
  skip_if_not(reticulate::py_module_available("pyscf"), "PySCF not available")
  s <- basis_summary(c("6-31g*", "cc-pvdz"), c("O", "H"))
  expect_equal(s$contracted, c("[3s2p1d]", "[2s]", "[3s2p1d]", "[2s1p]"))
  expect_equal(s$primitives[1], "(10s4p1d)")
  expect_equal(s$n_functions, c(14, 2, 14, 5))
})

test_that("plot_basis_exponents returns a ggplot", {
  skip_if_not(reticulate::py_module_available("pyscf"), "PySCF not available")
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot_basis_exponents(c("sto-3g", "6-31g*"), "O", interactive = FALSE), "ggplot")
})

test_that("basis_function_cube draws one basis function", {
  skip_if_not_installed("RPySCF")
  skip_if_not(reticulate::py_module_available("pyscf"), "PySCF not available")
  mol <- RPySCF::gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
                       basis = "sto-3g", verbose = 0)
  cb <- basis_function_cube(mol, "0 O 2s", nx = 20, ny = 20, nz = 20)
  expect_s3_class(cb, "ouroboros_cube")
  expect_true(max(cb$data) > 0)
  expect_identical(Ouroboros:::.ao_index(mol, "  1 H 1s "), 6L)
  expect_error(basis_function_cube(mol, "0 O 3d"), "ao_labels")
  expect_error(basis_function_cube(mol, 99), "out of range")
})
