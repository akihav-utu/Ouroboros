# addDipole() and NGLVieweR_mole(rotate = )

water_mol <- function() molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
                                 c(0.1173, -0.4692, -0.4692))

test_that("addDipole() draws a cylinder and a cone along the dipole", {
  w <- addDipole(NGLVieweR_mole(water_mol()), c(0, 0, -2), origin = c(0, 0, 0.1), scale = 0.5)
  a <- w$x$ouroboros$actions[[length(w$x$ouroboros$actions)]]
  expect_equal(a$type, "shape")
  expect_equal(a$name, "dipole")
  expect_equal(attr(w, "dipole"), c(0, 0, -2))
  expect_match(a$texts$text, "2.00 D")
  expect_error(addDipole(NGLVieweR_mole(water_mol()), c(0, 0, 1)), "origin")
  expect_error(addDipole(NGLVieweR_mole(water_mol()), c(0, 1), origin = c(0, 0, 0)), "three")
})

test_that("rotate turns the view basis about the screen axes", {
  b0 <- NGLVieweR_mole(water_mol())$x$ouroboros$view$basis
  b1 <- NGLVieweR_mole(water_mol(), rotate = c(90, 0, 0))$x$ouroboros$view$basis
  B0 <- matrix(b0, 4)[1:3, 1:3]; B1 <- matrix(b1, 4)[1:3, 1:3]
  expect_equal(B1[, 1], B0[, 1])                       # screen x axis unchanged
  expect_equal(abs(B1[, 2]), abs(B0[, 3]), tolerance = 1e-12)   # old normal now vertical
  expect_equal(crossprod(B1), diag(3), tolerance = 1e-12)       # still a rotation
  expect_equal(det(B1), 1, tolerance = 1e-12)
  b2 <- NGLVieweR_mole(water_mol(), orient = FALSE, rotate = c(0, 0, 90))$x$ouroboros$view$basis
  expect_equal(length(b2), 16)
})

test_that("addDipole() takes a PySCF result", {
  skip_if_no_pyscf()
  mol <- RPySCF::gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
                       basis = "sto-3g", verbose = 0)
  mf <- RPySCF::scf_RHF(mol)
  invisible(mf$kernel())
  w <- addDipole(NGLVieweR_mole(mf), mf)
  d <- attr(w, "dipole")
  expect_equal(sqrt(sum(d^2)), 1.725, tolerance = 1e-3)
  expect_lt(d[3], 0)                                   # points from O towards the H atoms
})
