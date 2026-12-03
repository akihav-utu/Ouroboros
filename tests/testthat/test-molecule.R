test_that("molecule() builds a normalised atom table", {
  m <- molecule(c("o", "h", "CL"), 1:3, 0, 0, formal_charge = c(0, 0, -1))
  expect_s3_class(m, "ouroboros_molecule")
  expect_equal(m$symbol, c("O", "H", "Cl"))
  expect_equal(m$formal_charge, c(0L, 0L, -1L))
  expect_null(attr(m, "bonds"))
  expect_equal(molecule(c(8, 1), 0, 0, 0:1)$symbol, c("O", "H"))
  expect_error(molecule("H", NA, 0, 0), "NA")
})

test_that("as_molecule() accepts data frames, text and files", {
  df <- data.frame(element = c("O", "H", "H"), x = 0, y = c(0, 0.76, -0.76),
                   z = c(0.12, -0.47, -0.47))
  expect_equal(as_molecule(df)$symbol, c("O", "H", "H"))
  expect_equal(nrow(as_molecule(write_sdf(water()))), 3)
  expect_equal(nrow(as_molecule(write_xyz(water()))), 3)
  expect_equal(nrow(as_molecule(write_pdb(water()))), 3)
  f <- tempfile(fileext = ".xyz")
  write_xyz(water(), f)
  expect_equal(as_molecule(f)$symbol, c("O", "H", "H"))
  expect_error(as_molecule("missing-file.sdf"), "not found")
})

test_that("guess_bonds() uses PySCF covalent radii", {
  b <- attr(guess_bonds(water()), "bonds")
  expect_equal(as.matrix(b[c("from", "to")]), cbind(from = 1:1, to = 2:3),
               ignore_attr = TRUE)
  h2 <- molecule(c("H", "H"), 0, 0, c(0, 0.74))
  expect_equal(nrow(attr(guess_bonds(h2), "bonds")), 1)
  far <- molecule(c("H", "H"), 0, 0, c(0, 3))
  expect_equal(nrow(attr(guess_bonds(far), "bonds")), 0)
  expect_equal(nrow(attr(guess_bonds(molecule("He", 0, 0, 0)), "bonds")), 0)
  expect_match(write_sdf(far), "  2  0  0")
  expect_equal(unname(Ouroboros:::.covalent_radius[c("H", "C", "O")]),
               c(0.31, 0.73, 0.66))
})

test_that("as_atom() gives PySCF atom input", {
  expect_equal(as_atom(water(), digits = 4),
               "O 0.0000 0.0000 0.1173; H 0.0000 0.7572 -0.4692; H 0.0000 -0.7572 -0.4692")
})

test_that("print shows the Hill formula", {
  expect_output(print(water()), "water: H2O, 3 atoms, no bonds")
  ch4o <- molecule(c("O", "C", "H", "H", "H", "H"), 0, 0, 0:5)
  expect_output(print(ch4o), "CH4O")
})
