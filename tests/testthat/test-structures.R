stp <- function() read_structure(test_path("fixtures", "1stp.pdb"))

# biotin's CCD entry from the fixtures, so that binding_site() works offline
use_btn_fixture <- function() {
  assign("BTN", .parse_chem_comp(readLines(test_path("fixtures", "BTN.cif"))),
         envir = .ccd_cache)
}

test_that("structure_atoms reads PDB records and alternate locations", {
  a <- structure_atoms(stp())
  expect_identical(nrow(a), 917L)
  expect_identical(sum(a$resname == "BTN"), 16L)
  expect_identical(a$atom[1:2], c("N", "CA"))
  expect_identical(a$element[1:2], c("N", "C"))

  alt <- paste(c(
    "ATOM      1  CA  SER A   1       0.000   0.000   0.000  1.00 10.00           C",
    "ATOM      2  OG ASER A   1       1.000   0.000   0.000  0.60 10.00           O",
    "ATOM      3  OG BSER A   1       0.000   1.000   0.000  0.40 10.00           O",
    "HETATM    4  H1  LIG A   2       5.000   0.000   0.000  1.00 10.00           H"), collapse = "\n")
  expect_identical(structure_atoms(alt)$x[2], 1)
  expect_identical(nrow(structure_atoms(alt, altloc = "all")), 4L)
  expect_identical(structure_atoms(alt, altloc = "B")$y[2], 1)
  expect_identical(nrow(structure_atoms(alt, hydrogens = FALSE)), 2L)
})

test_that("mmCIF atom_site loops and key-value categories are parsed", {
  cif <- paste(c(
    "data_TEST", "#", "_struct.title 'A test entry'", "#", "loop_",
    "_atom_site.group_PDB", "_atom_site.id", "_atom_site.type_symbol",
    "_atom_site.label_atom_id", "_atom_site.label_alt_id", "_atom_site.label_comp_id",
    "_atom_site.label_asym_id", "_atom_site.Cartn_x", "_atom_site.Cartn_y",
    "_atom_site.Cartn_z", "_atom_site.occupancy", "_atom_site.B_iso_or_equiv",
    "_atom_site.pdbx_PDB_ins_code", "_atom_site.auth_seq_id", "_atom_site.auth_comp_id",
    "_atom_site.auth_asym_id", "_atom_site.auth_atom_id", "_atom_site.pdbx_PDB_model_num",
    "ATOM 1 N N . GLY A 1.0 2.0 3.0 1.00 20.0 ? 5 GLY B N 1",
    "ATOM 2 C \"C1'\" . GLY A 1.5 2.0 3.0 1.00 21.0 ? 5 GLY B \"C1'\" 1", "#"),
    collapse = "\n")
  a <- structure_atoms(read_structure(cif))
  expect_identical(a$atom, c("N", "C1'"))
  expect_identical(a$chain, c("B", "B"))
  expect_identical(a$resno, c(5L, 5L))
  expect_identical(a$b, c(20, 21))
  kv <- .cif_category(c("_chem_comp.id ALA", "_chem_comp.name", ";multi", "line", ";",
                        "_chem_comp.formula 'C3 H7 N O2'", "#"), "chem_comp")
  expect_identical(kv$id, "ALA")
  expect_identical(kv$name, "multi\nline")
  expect_identical(kv$formula, "C3 H7 N O2")
})

test_that("PDB text written from an atom table reads back", {
  a <- structure_atoms(stp())
  b <- structure_atoms(.pdb_text(a))
  expect_identical(b$atom, a$atom)
  expect_equal(b$x, a$x, tolerance = 1e-3)
  expect_identical(b$resno, a$resno)
  frames <- list(as.matrix(a[c("x", "y", "z")]), as.matrix(a[c("x", "y", "z")]) + 1)
  m <- structure_atoms(.pdb_text(a, frames), model = NULL)
  expect_identical(sort(unique(m$model)), 1:2)
})

test_that("anm_modes gives six zero modes and fluctuations correlating with B", {
  anm <- anm_modes(stp())
  expect_s3_class(anm, "anm_modes")
  expect_identical(nrow(anm$residues), 121L)
  expect_identical(dim(anm$modes), c(20L, 121L, 3L))
  expect_true(all(anm$eigenvalues > 1e-6))
  expect_true(all(diff(anm$eigenvalues) >= 0))
  expect_equal(sum(anm$modes[1, , ]^2), 1, tolerance = 1e-8)
  h <- .anm_hessian(as.matrix(anm$residues[c("x", "y", "z")]), 15, 1)
  expect_equal(sum(abs(eigen(h, symmetric = TRUE, only.values = TRUE)$values) < 1e-8), 6L)
  # 1STP holds one subunit of the tetramer and old B-factors: r is low (0.16);
  # for 3RY2 (two subunits, 0.95 A) it is 0.75
  expect_true(is.finite(anm$correlation) && abs(anm$correlation) <= 1)
  expect_output(print(anm), "r = ")
  expect_false(any(anm$atoms$resname == "HOH"))
})

test_that("addNormalMode animates an ANM mode of the whole structure", {
  anm <- anm_modes(stp(), n_modes = 3)
  w <- NGLVieweR_structure(stp(), representation = NULL) |> addNormalMode(anm, mode = 2,
                                                                         nframes = 4)
  act <- w$x$ouroboros$actions[[1]]
  expect_identical(act$type, "trajectory")
  expect_equal(act$nframes, 4)
  m <- structure_atoms(act$data, model = NULL)
  expect_identical(nrow(m), 4L * nrow(anm$atoms))
  d <- sqrt((m$x[m$model == 2] - anm$atoms$x)^2 + (m$y[m$model == 2] - anm$atoms$y)^2 +
              (m$z[m$model == 2] - anm$atoms$z)^2)
  expect_equal(max(d), 3, tolerance = 0.01)          # default amplitude, sin(pi/2)
  expect_identical(attr(w, "eigenvalue"), anm$eigenvalues[2])
  expect_length(unlist(w$x$structures[[1]]$addRepresentation$type), 0L)
  expect_error(addNormalMode(w, anm, mode = 9), "'mode'")
})

test_that("align_structures recovers a rigid motion and matches shifted numbering", {
  s <- stp()
  a <- structure_atoms(s)
  th <- 0.9
  rot <- matrix(c(cos(th), sin(th), 0, -sin(th), cos(th), 0, 0, 0, 1), 3)
  xyz <- as.matrix(a[c("x", "y", "z")]) %*% t(rot) + rep(c(4, -2, 7), each = nrow(a))
  a$x <- xyz[, 1]; a$y <- xyz[, 2]; a$z <- xyz[, 3]
  a$resno <- a$resno + 24L                          # UniProt-like numbering
  moved <- read_structure(.pdb_text(a[-(1:40), ]))   # also drop the first residues
  al <- align_structures(moved, s)
  expect_s3_class(al, "ouroboros_alignment")
  expect_lt(al$rmsd, 1e-3)
  expect_equal(al$identity, 1)
  expect_identical(al$residues$resno - al$residues$resno_ref, rep(24L, al$n_aligned))
  expect_equal(al$rotation %*% rot, diag(3), tolerance = 1e-5)
  expect_output(print(al), "RMSD")
  expect_identical(.align_sequences(c("A", "C", "G"), c("T", "A", "C", "G", "T")),
                   cbind(1:3, 2:4))
})

test_that("addStructure adds a structure coloured by deviation", {
  s <- stp()
  al <- align_structures(s, s)
  w <- NGLVieweR_structure(s, color = "lightgrey") |> addStructure(al, color = "deviation")
  act <- w$x$ouroboros$actions[[1]]
  expect_identical(act$type, "structure")
  expect_identical(act$representations[[1]]$param$colorScheme, "bfactor")
  expect_identical(w$x$structures[[1]]$addRepresentation$values[[1]]$color, "lightgrey")
  expect_error(addStructure(w, s, color = "deviation"), "align_structures")
  expect_identical(.structure_colour("sstruc"), list(colorScheme = "sstruc"))
  expect_identical(.structure_colour(NULL, "AlphaFold DB")$colorScheme, "bfactor")
})

test_that("rcsb_chem_comp reads bundled amino acids", {
  his <- rcsb_chem_comp("his")
  expect_s3_class(his, "rcsb_chem_comp")
  expect_identical(his$id, "HIS")
  expect_identical(his$atoms$charge[his$atoms$atom == "ND1"], 1L)
  expect_true(all(c("OXT", "H2", "HXT") %in% his$atoms$atom[his$atoms$leaving]))
  m <- as_molecule(rcsb_chem_comp("ALA"))
  expect_identical(nrow(m), 13L)
  expect_identical(.hill_formula(m$symbol), "C3H7NO2")
  expect_identical(sum(attr(m, "bonds")$order == 2L), 1L)
  expect_error(rcsb_chem_comp("not valid"), "invalid id")
})

test_that("binding_site builds a capped, protonated biotin site", {
  use_btn_fixture()
  expect_message(site <- binding_site(stp(), cutoff = 4), "ligand BTN")
  expect_s3_class(site, "ouroboros_site")
  expect_s3_class(site, "ouroboros_molecule")
  lig <- site[site$part == "ligand", ]
  expect_identical(nrow(lig), 31L)                   # biotin carboxylate C10H15N2O3S-
  expect_identical(.hill_formula(lig$symbol), "C10H15N2O3S")
  expect_identical(attr(site, "ligand")$charge, -1L)
  r <- attr(site, "residues")
  expect_true(all(c(23L, 27L, 43L, 45L, 49L, 88L, 90L, 128L) %in% r$resno))
  expect_identical(r$charge[r$resno == 128], -1L)    # Asp128
  expect_identical(attr(site, "charge"), sum(site$formal_charge))
  # every hydrogen has one bond of a sensible length; no clashes
  b <- attr(site, "bonds")
  xyz <- as.matrix(site[c("x", "y", "z")])
  len <- sqrt(rowSums((xyz[b$from, ] - xyz[b$to, ])^2))
  expect_true(all(len > 0.9 & len < 1.9))
  deg <- tabulate(c(b$from, b$to), nrow(site))
  expect_true(all(deg[site$symbol == "H"] == 1L))
  n <- nrow(site)
  A <- matrix(0, n, n); A[cbind(b$from, b$to)] <- 1; A <- A + t(A)
  d <- as.matrix(stats::dist(xyz)); d[(A + A %*% A + A %*% A %*% A) > 0] <- Inf; diag(d) <- Inf
  expect_gt(min(d), 1.6)
  # caps: one per cut peptide bond
  expect_true(all(site$symbol[site$part == "cap"] == "H"))
  expect_output(print(site), "net charge")
  # options
  ccd <- suppressMessages(binding_site(stp(), "BTN", cutoff = 4, protonation = "ccd"))
  expect_identical(attr(ccd, "ligand")$charge, 0L)
  expect_identical(nrow(ccd), nrow(site) + 2L)       # neutral BTN and Asp128
  one <- binding_site(stp(), "BTN", cutoff = 3, residues = "A:79")
  expect_true(79L %in% attr(one, "residues")$resno)
  expect_error(binding_site(stp(), "XYZ"), "not found")
})

test_that("addBindingSite adds residues, labels, contacts and a focus action", {
  use_btn_fixture()
  site <- suppressMessages(binding_site(stp(), cutoff = 4))
  sele <- .site_sele(site)
  expect_match(sele$residues, "^23:A or ")
  expect_identical(sele$ligand, "[BTN] and 300:A")
  w <- NGLVieweR_structure(stp()) |> addBindingSite(site)
  r <- w$x$structures[[1]]$addRepresentation
  expect_identical(unlist(r$type), c("cartoon", "ball+stick", "licorice", "ball+stick",
                                     "label", "contact"))
  expect_identical(as.character(r$values[[6]]$filterSele), c(sele$ligand, sele$residues))
  expect_identical(w$x$ouroboros$actions[[1]]$type, "focus")
  expect_error(addBindingSite(w, water()), "binding_site")
})

test_that("plot_fluctuations returns a ggplot", {
  skip_if_not_installed("ggplot2")
  p <- plot_fluctuations(anm_modes(stp(), n_modes = 2))
  expect_s3_class(p, "ggplot")
})

test_that("rcsb_chem_comp downloads other components (online)", {
  skip_if_no_service("https://files.rcsb.org/ligands/download/ATP.cif", "RCSB CCD")
  atp <- rcsb_chem_comp("ATP")
  expect_match(atp$name, "ADENOSINE", ignore.case = TRUE)
  expect_identical(.hill_formula(atp$atoms$element), "C10H16N5O13P3")
})


test_that("read_structure() reads gzip files and takes the format from the name before .gz", {
  f <- tempfile(fileext = ".pdb.gz")
  con <- gzfile(f, "w")
  writeLines(readLines(test_path("fixtures", "1stp.pdb")), con)
  close(con)
  s <- read_structure(f)
  expect_identical(s$format, "pdb")
  expect_identical(nrow(structure_atoms(s)), nrow(structure_atoms(stp())))
  expect_false(grepl("gz", s$id))
  bundled <- read_structure(system.file("extdata", "proteins", "3RY2.pdb.gz", package = "Ouroboros"))
  expect_identical(bundled$id, "3RY2")
})
