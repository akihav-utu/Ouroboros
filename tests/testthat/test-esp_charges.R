water_b3lyp <- function(basis = "aug-cc-pvdz") {
  mol <- RPySCF::pyscf_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
                         basis = basis, verbose = 0L)
  mf <- RPySCF::dft_RKS(mol)
  mf$xc <- "b3lyp"
  mf$kernel()
  mf
}

test_that("esp_charges() fits the potential with the total charge fixed", {
  skip_if_no_pyscf()
  mf <- water_b3lyp()
  q <- esp_charges(mf)
  expect_named(q, c("O", "H", "H"))
  expect_equal(sum(q), 0, tolerance = 1e-10)
  expect_true(q[[1]] < -0.5 && q[[2]] > 0.25)
  expect_equal(q[[2]], q[[3]], tolerance = 0.01)
  expect_lt(attr(q, "rrms"), 0.3)
  pts <- attr(q, "points")
  expect_equal(nrow(pts), attr(q, "n_points"))
  # no point closer to an atom than 1.4 times its radius
  xyz <- cbind(c(0, 0, 0), c(0, 0.7572, -0.7572), c(0.1173, -0.4692, -0.4692))
  dmin <- sapply(1:3, function(a) min(sqrt(colSums((t(pts[c("x", "y", "z")]) - xyz[a, ])^2))))
  expect_true(all(dmin >= 1.4 * c(1.40, 1.20, 1.20) - 1e-6))

  # with the dipole constraint the charges give the dipole of the density
  qd <- esp_charges(mf, dipole = TRUE)
  mu <- as.vector(mf$dip_moment(unit = "AU", verbose = 0L))
  expect_equal(colSums(xyz / Ouroboros:::.BOHR * qd), mu, tolerance = 1e-8)
  expect_equal(sum(qd), 0, tolerance = 1e-10)
})

test_that("esp_charges() handles a linear molecule and a charged one", {
  skip_if_no_pyscf()
  mol <- RPySCF::pyscf_M(atom = "C 0 0 0; O 0 0 1.16; O 0 0 -1.16", basis = "cc-pvdz", verbose = 0L)
  mf <- RPySCF::scf_RHF(mol)
  mf$kernel()
  q <- esp_charges(mf, dipole = TRUE)          # redundant constraints for a linear molecule
  expect_equal(sum(q), 0, tolerance = 1e-10)
  expect_equal(q[[2]], q[[3]], tolerance = 1e-3)
  expect_gt(q[[1]], 0.5)
  ion <- RPySCF::pyscf_M(atom = "O 0 0 0; H 0 0 0.97", basis = "cc-pvdz", charge = -1L, verbose = 0L)
  mf_ion <- RPySCF::scf_RHF(ion)
  mf_ion$kernel()
  expect_equal(sum(esp_charges(mf_ion)), -1, tolerance = 1e-10)
})

test_that("atomic_charges(method = 'iao') sums to the charge and is basis-stable", {
  skip_if_no_pyscf()
  small <- atomic_charges(water_b3lyp("cc-pvdz"), "iao")
  large <- atomic_charges(water_b3lyp("aug-cc-pvtz"), "iao")
  expect_equal(sum(small), 0, tolerance = 1e-8)
  expect_lt(abs(small[[1]] - large[[1]]), 0.08)
  # an open-shell result: the OH radical
  mol <- RPySCF::pyscf_M(atom = "O 0 0 0; H 0 0 0.97", basis = "cc-pvdz", spin = 1L, verbose = 0L)
  mf <- RPySCF::scf_UHF(mol)
  mf$kernel()
  q <- atomic_charges(mf, "iao")
  expect_equal(sum(q), 0, tolerance = 1e-8)
  expect_lt(q[[1]], 0)
})
