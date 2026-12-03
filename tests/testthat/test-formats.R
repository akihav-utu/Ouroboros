test_that("SDF round trip keeps coordinates, bonds and charges", {
  m <- water()
  m$formal_charge <- c(-1L, 0L, 0L)
  attr(m, "bonds") <- data.frame(from = 1L, to = 2L, order = 1L)
  txt <- write_sdf(m)
  expect_match(txt, "V2000")
  expect_match(txt, "M  CHG  1   1  -1")
  r <- read_sdf(txt)
  expect_equal(r$symbol, m$symbol)
  expect_equal(r$y, m$y, tolerance = 1e-4)
  expect_equal(r$formal_charge, m$formal_charge)
  expect_equal(nrow(attr(r, "bonds")), 1)
  expect_equal(attr(r, "title"), "water")
})

test_that("read_sdf() reads data fields, records and atom-block charges", {
  rec <- function(title, chg) c(title, "", "",
    "  1  0  0  0  0  0  0  0  0  0999 V2000",
    sprintf("    0.0000    0.0000    0.0000 N   0%3d  0  0  0  0  0  0  0  0  0  0", chg),
    "M  END", "> <PUBCHEM_COMPOUND_CID>", "123", "", "$$$$")
  txt <- c(rec("first", 3L), rec("second", 5L))
  a <- read_sdf(txt)
  expect_equal(a$formal_charge, 1L)
  expect_equal(attr(a, "properties")$PUBCHEM_COMPOUND_CID, "123")
  b <- read_sdf(txt, record = 2)
  expect_equal(attr(b, "title"), "second")
  expect_equal(b$formal_charge, -1L)
  expect_error(read_sdf(txt, record = 3), "not found")
})

test_that("XYZ round trip and multiple frames", {
  txt <- write_xyz(list(water(), water()))
  frames <- read_xyz(txt, frame = NULL)
  expect_length(frames, 2)
  expect_equal(frames[[2]]$z, water()$z, tolerance = 1e-8)
  expect_equal(read_xyz("1\n\n8 0 0 0")$symbol, "O")
})

test_that("PDB round trip with CONECT bonds and residue per atom", {
  txt <- write_pdb(water(), residue_per_atom = TRUE)
  lines <- strsplit(txt, "\n")[[1]]
  het <- grep("^HETATM", lines, value = TRUE)
  expect_equal(nchar(het[1]), 78)
  expect_equal(as.integer(substr(het, 23, 26)), 1:3)
  expect_equal(trimws(substr(het, 77, 78)), c("O", "H", "H"))
  r <- read_pdb(txt)
  expect_equal(r$y, water()$y, tolerance = 1e-3)
  expect_equal(nrow(attr(r, "bonds")), 2)
})

test_that("PDB CONECT records carry double and triple bonds", {
  m <- molecule(c("C", "C", "C", "N"), x = c(0, 1.34, 2.1, 3.25), y = 0, z = 0,
                bonds = data.frame(from = 1:3, to = 2:4, order = c(2L, 1L, 3L)))
  txt <- write_pdb(m)
  expect_match(txt, "CONECT    1    2    2\n", fixed = TRUE)
  expect_match(txt, "CONECT    3    2    4    4    4\n", fixed = TRUE)
  expect_identical(attr(read_pdb(txt), "bonds")$order, c(2L, 1L, 3L))
})

test_that("read_cube() reads the grid in PySCF's order", {
  cb <- read_cube(toy_cube_text())
  expect_s3_class(cb, "ouroboros_cube")
  expect_equal(cb$n, c(2L, 3L, 4L))
  expect_equal(dim(cb$data), c(2L, 3L, 4L))
  expect_equal(cb$data[2, 3, 4], 2 + 30 + 400)
  expect_equal(cb$data[1, 2, 3], 1 + 20 + 300)
  expect_equal(cb$molecule$z, c(0, 1.4 * Ouroboros:::.BOHR))
  expect_equal(cb$origin, c(-1, -1, -1))
})

test_that("write_cube() round trip and cube arithmetic", {
  cb <- read_cube(toy_cube_text())
  back <- read_cube(write_cube(cb))
  expect_equal(back$data, cb$data, tolerance = 1e-5)
  expect_equal(back$molecule$z, cb$molecule$z, tolerance = 1e-6)
  d <- cb - cb
  expect_equal(max(abs(d$data)), 0)
  expect_equal((2 * cb)$data, 2 * cb$data)
  expect_equal((-cb)$data, -cb$data)
  other <- cb
  other$origin <- other$origin + 1
  expect_error(cb - other, "same grid")
  expect_output(print(cb), "2 x 3 x 4 grid, 2 atoms")
})

test_that("as_molecule() takes the atoms of a cube file", {
  f <- tempfile(fileext = ".cube")
  writeLines(toy_cube_text(), f)
  m <- as_molecule(f)
  expect_equal(m$symbol, c("H", "H"))
  expect_equal(nrow(as_molecule(paste(toy_cube_text(), collapse = "\n"),
                                format = "cube")), 2)
  w <- NGLVieweR_mole(f) |> addCube(f)
  expect_equal(vapply(w$x$structures, `[[`, "", "file_ext"), "sdf")
  expect_equal(w$x$ouroboros$actions[[1]]$type, "volume")
})

test_that("read_sdf() reads V3000 molfiles", {
  v3 <- c("water", "  test", "", "  0  0  0     0  0            999 V3000",
          "M  V30 BEGIN CTAB", "M  V30 COUNTS 3 2 0 0 0",
          "M  V30 BEGIN ATOM",
          "M  V30 1 O 0 0 0.1173 0 CHG=-1",
          "M  V30 2 H 0 0.7572 -0.4692 0",
          "M  V30 3 H 0 -0.7572 -0.4692 -", "M  V30 0",
          "M  V30 END ATOM", "M  V30 BEGIN BOND",
          "M  V30 1 1 1 2", "M  V30 2 1 1 3", "M  V30 END BOND",
          "M  V30 END CTAB", "M  END", "$$$$")
  m <- read_sdf(v3)
  expect_equal(m$symbol, c("O", "H", "H"))
  expect_equal(m$formal_charge, c(-1L, 0L, 0L))
  expect_equal(m$y, c(0, 0.7572, -0.7572))
  expect_equal(nrow(attr(m, "bonds")), 2)
})

test_that("write_pdb() writes models for a list of frames", {
  txt <- write_pdb(list(water(), water()))
  lines <- strsplit(txt, "\n")[[1]]
  expect_equal(sum(grepl("^MODEL", lines)), 2)
  expect_equal(sum(grepl("^ENDMDL", lines)), 2)
  expect_equal(sum(grepl("^HETATM", lines)), 6)
  expect_equal(sum(grepl("^CONECT", lines)), 3)
  expect_equal(nrow(read_pdb(txt)), 3)
  expect_error(write_pdb(list(water(), molecule("H", 0, 0, 0))), "same number")
})

test_that("as_molecule() reads molden geometry without PySCF", {
  mo <- c("[Molden Format]", "[Title]", "water", "[Atoms] AU",
          "O 1 8 0.0 0.0 0.0", "H 2 1 0.0 1.4 1.1", "X 3 0 0.0 -1.4 1.1", "[GTO]")
  m <- as_molecule(paste(mo, collapse = "\n"))
  expect_equal(m$symbol, c("O", "H", "X"))
  expect_equal(m$ghost, c(FALSE, FALSE, TRUE))
  expect_equal(m$y[2], 1.4 * Ouroboros:::.BOHR)
  expect_equal(attr(m, "title"), "water")
})

test_that("molecule() handles ghost labels and unknown symbols", {
  g <- molecule(c("O", "ghost-H", "X:H"), 0, 0, 0:2)
  expect_equal(g$symbol, c("O", "H", "H"))
  expect_equal(g$ghost, c(FALSE, TRUE, TRUE))
  expect_match(as_atom(g), "X-H 0.000000 0.000000 1.000000")
  expect_equal(molecule("Cl1", 0, 0, 0)$symbol, "Cl")
  expect_error(molecule("Qq", 0, 0, 0), "unknown element")
})
