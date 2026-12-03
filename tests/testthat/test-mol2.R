acetate <- function() molecule(c("C", "C", "O", "O", "H", "H", "H"),
  x = c(0, 1.52, 2.15, 2.15, -0.36, -0.36, -0.36),
  y = c(0, 0, 1.09, -1.09, 1.03, -0.51, -0.51),
  z = c(0, 0, 0, 0, 0, 0.89, -0.89),
  formal_charge = c(0, 0, 0, -1, 0, 0, 0),
  bonds = data.frame(from = c(1, 2, 2, 1, 1, 1), to = c(2, 3, 4, 5, 6, 7),
                     order = c(1, 2, 1, 1, 1, 1)), title = "acetate")

# Third-party style: Corina/SYBYL types, aromatic bonds, carboxylate as 'ar',
# partial charges, no UNITY_ATOM_ATTR, a lone pair, non-sequential ids
benzoate_mol2 <- c(
  "# benzoate", "@<TRIPOS>MOLECULE", "benzoate", " 10 10 1 0 0", "SMALL", "GASTEIGER", "",
  "@<TRIPOS>ATOM",
  "  11 C1   1.3970  0.0000 0.0 C.ar  1 BZO -0.05",
  "  12 C2   0.6985  1.2099 0.0 C.ar  1 BZO -0.06",
  "  13 C3  -0.6985  1.2099 0.0 C.ar  1 BZO -0.06",
  "  14 C4  -1.3970  0.0000 0.0 C.ar  1 BZO -0.06",
  "  15 C5  -0.6985 -1.2099 0.0 C.ar  1 BZO -0.06",
  "  16 C6   0.6985 -1.2099 0.0 C.ar  1 BZO -0.06",
  "  17 C7   2.9070  0.0000 0.0 C.2   1 BZO  0.10",
  "  18 O1   3.5000  1.0900 0.0 O.co2 1 BZO -0.55",
  "  19 O2   3.5000 -1.0900 0.0 O.co2 1 BZO -0.55",
  "  20 LP1  4.0000  1.5000 0.0 LP    1 BZO  0.00",
  "@<TRIPOS>BOND",
  " 1 11 12 ar", " 2 12 13 ar", " 3 13 14 ar", " 4 14 15 ar", " 5 15 16 ar",
  " 6 16 11 ar", " 7 11 17 1", " 8 17 18 ar", " 9 17 19 ar", "10 18 20 1",
  "@<TRIPOS>SUBSTRUCTURE", " 1 BZO 11 GROUP")

test_that("MOL2 round trip keeps coordinates, bonds, charges and types", {
  txt <- write_mol2(acetate())
  expect_match(txt, "@<TRIPOS>UNITY_ATOM_ATTR\n4 1\ncharge -1", fixed = TRUE)
  expect_match(txt, "NO_CHARGES")
  r <- read_mol2(txt)
  expect_identical(r$atom_type, c("C.3", "C.2", "O.co2", "O.co2", "H", "H", "H"))
  expect_equal(r$x, acetate()$x, tolerance = 1e-4)
  expect_identical(r$formal_charge, acetate()$formal_charge)
  expect_identical(attr(r, "bonds")$order, attr(acetate(), "bonds")$order)
  expect_identical(attr(r, "title"), "acetate")
  expect_null(r$partial_charge)
  # partial charges are written and read back
  r2 <- read_mol2(write_mol2(acetate(), charges = seq(-0.3, 0.3, by = 0.1)))
  expect_equal(r2$partial_charge, seq(-0.3, 0.3, by = 0.1))
  expect_error(write_mol2(acetate(), charges = 1), "one value per atom")
})

test_that("read_mol2() reads SYBYL files without formal charges", {
  m <- read_mol2(benzoate_mol2)
  expect_identical(nrow(m), 9L)                       # lone pair dropped
  expect_identical(m$symbol, c(rep("C", 7), "O", "O"))
  expect_identical(m$label[8], "O1")
  b <- attr(m, "bonds")
  expect_identical(nrow(b), 9L)
  expect_identical(sum(b$order == 4L), 6L)            # aromatic ring
  expect_identical(sort(b$order[b$from == 7 | b$to == 7]), c(1L, 1L, 2L))
  expect_identical(sum(m$formal_charge), -1L)          # carboxylate inferred
  expect_equal(m$partial_charge[8], -0.55)
  expect_identical(attr(m, "properties")$charge_type, "GASTEIGER")
})

test_that("multi-molecule MOL2, format detection and errors", {
  two <- c(strsplit(write_mol2(acetate()), "\n")[[1]], benzoate_mol2)
  expect_identical(nrow(read_mol2(two, record = 2)), 9L)
  expect_error(read_mol2(two, record = 3), "not found")
  expect_error(read_mol2("no mol2 here\nat all"), "MOLECULE")
  expect_identical(nrow(as_molecule(benzoate_mol2)), 9L)
  f <- withr::local_tempfile(fileext = ".mol2")
  write_mol2(acetate(), file = f)
  expect_identical(nrow(as_molecule(f)), 7L)
})

test_that("write_mol2() types amides, ammonium and molecules without bonds", {
  nma <- molecule(c("C", "C", "O", "N", "C"), x = c(0, 1.5, 2.1, 2.2, 3.6),
                  y = c(0, 0, 1.0, -1.1, -1.1), z = 0,
                  bonds = data.frame(from = c(1, 2, 2, 4), to = c(2, 3, 4, 5),
                                     order = c(1, 2, 1, 1)))
  r <- read_mol2(write_mol2(nma))
  expect_identical(r$atom_type, c("C.3", "C.2", "O.2", "N.am", "C.3"))
  expect_match(write_mol2(nma), "     3     2     4 am", fixed = TRUE)
  nh4 <- molecule(c("N", "H", "H", "H", "H"), x = c(0, 1, -1, 0, 0), y = c(0, 0, 0, 1, -1),
                  z = 0, formal_charge = c(1, 0, 0, 0, 0),
                  bonds = data.frame(from = 1, to = 2:5, order = 1))
  expect_identical(read_mol2(write_mol2(nh4))$atom_type[1], "N.4")
  w <- read_mol2(write_mol2(water()))                  # bonds guessed
  expect_identical(nrow(attr(w, "bonds")), 2L)
  expect_identical(w$atom_type, c("O.3", "H", "H"))
})

test_that("RDKit reads write_mol2() output as the same molecule", {
  skip_if_no_rdkit()
  Chem <- reticulate::import("rdkit.Chem")
  smi <- c(isoindigo = "O=C1Nc2ccccc2/C1=C1\\C(=O)Nc2ccccc21",
           glycine_zwitterion = "[NH3+]CC(=O)[O-]", acetate = "CC(=O)[O-]",
           methylammonium = "C[NH3+]", pyridine = "c1ccncc1",
           nmethylacetamide = "CC(=O)NC", dimethylsulfone = "CS(C)(=O)=O",
           lalanine = "C[C@H](N)C(=O)O")
  for (nm in names(smi)) {
    m <- smiles_molecule(smi[[nm]])
    ref <- molecule_inchi(m)
    rd <- Chem$MolFromMol2Block(write_mol2(m), removeHs = FALSE)
    expect_false(is.null(rd), label = nm)
    if (!is.null(rd)) {
      Chem$AssignStereochemistryFrom3D(rd)
      expect_identical(Chem$MolToInchi(rd), ref, label = nm)
    }
    expect_identical(molecule_inchi(read_mol2(write_mol2(m))), ref, label = nm)
  }
})
