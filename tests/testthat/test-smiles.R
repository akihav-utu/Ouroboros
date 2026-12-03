test_that("smiles_molecule explains a missing RDKit", {
  local_mocked_bindings(.has_rdkit = function() FALSE)
  expect_error(smiles_molecule("O"), "rdkit")
})

test_that("smiles_molecule builds (E)-isoindigo", {
  skip_if_no_rdkit()
  iso <- smiles_molecule("O=C1Nc2ccccc2/C1=C1\\C(=O)Nc2ccccc21", title = "isoindigo")
  expect_s3_class(iso, "ouroboros_molecule")
  expect_identical(nrow(iso), 30L)
  expect_identical(.hill_formula(iso$symbol), "C16H10N2O2")
  pr <- attr(iso, "properties")
  expect_identical(pr$cip, "E")
  expect_identical(pr$forcefield, "MMFF")
  o <- iso[iso$symbol == "O", c("x", "y", "z")]
  expect_gt(sqrt(sum((o[1, ] - o[2, ])^2)), 4)        # trans carbonyls
  iso2 <- smiles_molecule("O=C1Nc2ccccc2/C1=C1\\C(=O)Nc2ccccc21")
  expect_equal(iso$x, iso2$x)                          # fixed seed
})

test_that("smiles_molecule keeps charges and rejects bad SMILES", {
  skip_if_no_rdkit()
  m <- smiles_molecule("C[NH3+]", forcefield = "UFF")
  expect_identical(sum(m$formal_charge), 1L)
  expect_identical(attr(m, "properties")$forcefield, "UFF")
  expect_error(smiles_molecule("C1CC"), "could not parse")
})

test_that("InChI functions explain a missing RDKit", {
  local_mocked_bindings(.has_rdkit = function() FALSE)
  expect_error(inchi_molecule("InChI=1S/H2O/h1H2"), "inchi_molecule\\(\\) needs .*rdkit")
  expect_error(molecule_inchi(water()), "molecule_inchi\\(\\) needs")
})

test_that("inchi_molecule builds L-alanine with its stereocentre", {
  skip_if_no_rdkit()
  inchi <- "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1"
  ala <- inchi_molecule(inchi, title = "L-alanine")
  expect_identical(.hill_formula(ala$symbol), "C3H7NO2")
  pr <- attr(ala, "properties")
  expect_identical(pr$cip, "S")
  expect_identical(pr$inchi, inchi)
  expect_identical(pr$inchikey, "QNAYBMKLOCPYGJ-REOHCLBHSA-N")
  expect_identical(molecule_inchi(ala), inchi)
  expect_identical(molecule_inchi(ala, key = TRUE), pr$inchikey)
  expect_identical(molecule_smiles(ala), "C[C@H](N)C(=O)O")
  expect_identical(nrow(as_molecule(inchi)), 13L)
  expect_error(inchi_molecule("InChI=1S/garbage"), "could not parse")
})

test_that("molecule_inchi works from coordinates only (XYZ)", {
  skip_if_no_rdkit()
  iso <- smiles_molecule("O=C1Nc2ccccc2/C1=C1\\C(=O)Nc2ccccc21")
  ref <- attr(iso, "properties")$inchi
  expect_identical(molecule_inchi(iso), ref)
  expect_identical(molecule_inchi(read_xyz(write_xyz(iso))), ref)    # E from 3-D
  ma <- smiles_molecule("C[NH3+]")
  expect_identical(molecule_inchi(read_xyz(write_xyz(ma)), charge = 1),
                   molecule_inchi(ma))
  expect_identical(molecule_smiles(read_xyz(write_xyz(ma)), charge = 1), "C[NH3+]")
})
