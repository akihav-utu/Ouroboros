test_that("pubchem_cids() finds compounds by name and SMILES", {
  skip_if_no_pubchem()
  expect_equal(pubchem_cids("caffeine"), 2519L)
  expect_equal(pubchem_cids("CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "smiles"), 2519L)
  expect_length(pubchem_cids("no-such-compound-xyzzy"), 0)
})

test_that("pubchem_sdf() and pubchem_molecule() return 3-D structures", {
  skip_if_no_pubchem()
  m <- read_sdf(pubchem_sdf(2519))
  expect_equal(nrow(m), 24)
  expect_equal(nrow(attr(m, "bonds")), 25)
  expect_gt(diff(range(m$z)), 0)
  cf <- pubchem_molecule("caffeine")
  expect_equal(attr(cf, "title"), "PubChem CID 2519")
  f <- tempfile(fileext = ".sdf")
  pubchem_sdf(2519, record_type = "2d", file = f)
  expect_equal(nrow(read_sdf(f)), 24)
})

test_that("pubchem_property() returns a data frame", {
  skip_if_no_pubchem()
  p <- pubchem_property(c(2519, 962), c("MolecularFormula", "IUPACName"))
  expect_equal(p$CID, c(2519L, 962L))
  expect_equal(p$MolecularFormula, c("C8H10N4O2", "H2O"))
})

test_that("PubChem faults become pubchem_error conditions", {
  skip_if_no_pubchem()
  e <- tryCatch(pubchem_sdf("no-such-compound-xyzzy", "name"),
                pubchem_error = function(e) e)
  expect_s3_class(e, "pubchem_error")
  expect_equal(e$code, "PUGREST.NotFound")
})

test_that("pubchem_mole() builds a PySCF Mole with the formal charge", {
  skip_if_no_pubchem()
  skip_if_no_pyscf()
  mol <- pubchem_mole("ammonium", verbose = 0)
  expect_equal(mol$natm, 5)
  expect_equal(mol$charge, 1)
})

test_that("synonyms, conformers and structure searches", {
  skip_if_no_pubchem()
  expect_true("caffeine" %in% tolower(pubchem_synonyms(2519)))
  ids <- pubchem_conformers(2519)
  expect_gte(length(ids), 1)
  expect_equal(nrow(read_sdf(pubchem_conformer_sdf(ids[1]))), 24)
  sim <- pubchem_search("CN1C=NC2=C1C(=O)N(C(=O)N2C)C", threshold = 95,
                        max_records = 5)
  expect_true(2519L %in% sim)
  expect_lte(length(sim), 5)
  sub <- pubchem_search("c1ccccc1O", type = "fastsubstructure", max_records = 3)
  expect_length(sub, 3)
})
