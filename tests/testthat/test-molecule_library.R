# Molecule libraries (R/molecule_library.R) and the SDF parts they use

# The viewer of a gallery page (the page may start with an introduction)
gallery_widget <- function(g) {
  if (inherits(g, "htmlwidget")) return(g)
  if (is.list(g)) for (x in g) { w <- gallery_widget(x); if (!is.null(w)) return(w) }
  NULL
}

water <- function() {
  molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
           c(0.1173, -0.4692, -0.4692), title = "water")
}

test_that("write_sdf writes data fields and multi-record files; read_sdf reads all", {
  w <- water()
  attr(w, "properties") <- list(NAME = "water", NOTE = "line 1\nline 2")
  txt <- write_sdf(list(w, w), properties = TRUE)
  expect_equal(sum(strsplit(txt, "\n")[[1]] == "$$$$"), 2)
  all <- read_sdf(txt, record = NULL)
  expect_length(all, 2)
  expect_equal(attr(all[[2]], "properties")$NOTE, "line 1\nline 2")
  expect_equal(attr(read_sdf(txt, record = 2), "properties")$NAME, "water")
  # no data fields by default (unchanged output)
  expect_false(grepl("<NAME>", write_sdf(w)))
  expect_error(write_sdf(w, properties = list(1)), "named list")
})

test_that("V3000 records keep full-precision coordinates, charges and fields", {
  w <- water()
  w$y[2] <- 0.757212345678
  w$formal_charge[1] <- -1L
  attr(w, "properties") <- list(NAME = "w")
  txt <- write_sdf(w, version = "V3000", properties = TRUE)
  expect_match(txt, "V3000")
  r <- read_sdf(txt)
  expect_equal(r$y[2], 0.757212345678, tolerance = 1e-10)
  expect_equal(r$formal_charge, c(-1L, 0L, 0L))
  expect_equal(nrow(attr(r, "bonds")), 2)
  expect_equal(attr(r, "properties")$NAME, "w")
  # V2000 rounds to 4 decimals
  expect_equal(read_sdf(write_sdf(w))$y[2], 0.7572)
})

test_that("write_molecule_library fills the fields and molecule_library reads them", {
  f <- withr::local_tempfile(fileext = ".sdf")
  w <- water()
  n <- molecule(c("N", "N"), c(0, 0), c(0, 0), c(0, 1.1), title = "")
  write_molecule_library(list(water = w, dinitrogen = n), f, category = "test",
                         caption = c("Water", "N2"), spin = c(0, 0))
  lib <- molecule_library(f)
  expect_s3_class(lib, "ouroboros_library")
  expect_equal(names(lib), c("water", "dinitrogen"))
  df <- as.data.frame(lib)
  expect_equal(df$formula, c("H2O", "N2"))
  expect_equal(df$category, c("test", "test"))
  expect_equal(df$charge, c(0L, 0L))
  expect_equal(df$caption, c("Water", "N2"))
  expect_equal(attr(lib$dinitrogen, "title"), "dinitrogen")   # empty title -> NAME
  expect_s3_class(lib["water"], "ouroboros_library")
  expect_output(print(lib), "2 molecules in 1 categories")
  expect_equal(nrow(library_molecule("WATER", f)), 3)
  expect_error(library_molecule("benzene", lib), "no molecule 'benzene'")
})

test_that("the starter library has 40 molecules with their fields", {
  lib <- molecule_library()
  df <- as.data.frame(lib)
  expect_equal(nrow(df), 40)
  expect_false(anyDuplicated(df$name) > 0)
  expect_equal(length(unique(df$category)), 6)
  for (f in c("formula", "point_group", "caption", "smiles")) expect_false(anyNA(df[[f]]), info = f)
  expect_false(anyNA(df$pubchem_cid))
  expect_equal(df$spin[df$name == "oxygen"], 2L)
  expect_equal(df$point_group[df$name == "benzene"], "D6h")
  expect_equal(df$point_group[df$name == "chromium_hexacarbonyl"], "Oh")
  expect_false(any(c("glycine", "alanine", "adenine") %in% df$name))   # in "biomolecules"
  # formulas agree with the atoms
  expect_equal(vapply(lib, function(m) .hill_formula(m$symbol), ""), setNames(df$formula, df$name))
  # benzene: oriented in the symmetry frame (ring in the xy plane), exact D6h
  b <- library_molecule("Benzene", lib)
  expect_equal(max(abs(b$z)), 0, tolerance = 1e-8)
  d <- sqrt(b$x^2 + b$y^2)[b$symbol == "C"]
  expect_equal(diff(range(d)), 0, tolerance = 1e-8)
  expect_identical(names(molecule_library("molecules")), names(lib))
})

test_that("the biomolecule library has the nucleobases and 22 amino acids", {
  bio <- molecule_library("biomolecules")
  df <- as.data.frame(bio)
  expect_equal(nrow(df), 28)
  expect_equal(sum(df$category == "nucleobases"), 6)
  expect_equal(sum(grepl("^amino acids", df$category)), 22)
  expect_true(all(c("adenine", "guanine", "cytosine", "thymine", "uracil", "tryptophan",
                    "selenocysteine", "pyrrolysine") %in% df$name))
  expect_equal(vapply(bio, function(m) .hill_formula(m$symbol), ""), setNames(df$formula, df$name))
  expect_true(all(df$charge == 0L))
  # purines as 9H tautomers (H on the imidazole N next to the C bonded to N3)
  expect_match(df$smiles[df$name == "adenine"], "[nH]", fixed = TRUE)
  expect_identical(df$smiles[df$name == "adenine"], "Nc1ncnc2[nH]cnc12")
  expect_error(molecule_library("proteins"), "proteins")
})

test_that("library_mole builds a Mole with charge, spin and full symmetry", {
  skip_if_no_pyscf()
  o2 <- library_mole("oxygen", verbose = 0L)
  expect_equal(o2$spin, 2L)
  bz <- library_mole("benzene", symmetry = TRUE, verbose = 0L)
  expect_equal(bz$topgroup, "D6h")
  fc <- library_mole("ferrocene", symmetry = TRUE, verbose = 0L)
  expect_equal(fc$topgroup, "D5h")
})

test_that("NGLVieweR_library makes one gallery with captions", {
  g <- NGLVieweR_library(category = "diatomics")
  expect_s3_class(g, "shiny.tag.list")
  w <- gallery_widget(g)
  act <- w$x$ouroboros$actions[[length(w$x$ouroboros$actions)]]
  expect_equal(act$type, "gallery")
  expect_length(act$items, 8)                     # H2, N2, O2, CO, HF, LiH, LiF, HI
  expect_equal(act$items[[3]]$title, "Oxygen (triplet)")
  expect_match(act$items[[3]]$caption, "2S = 2")
  expect_match(act$items[[3]]$caption, "D<sub>&infin;h</sub>", fixed = TRUE)
  expect_match(act$items[[3]]$caption, "ouro-more-box", fixed = TRUE)
  expect_length(gallery_widget(NGLVieweR_library(names = c("water", "benzene")))$x$ouroboros$actions[[1]]$items, 2)
  expect_error(NGLVieweR_library(category = "metals"), "no category 'metals'")
  # multiple bonds: one button per view; none with multiple_bonds = FALSE
  types <- vapply(act$items[[2]]$actions, function(a) a$type, "")
  expect_true("bondorder" %in% types)
  expect_true("style" %in% types)
  g0 <- NGLVieweR_library(names = "water", multiple_bonds = FALSE, styles = NULL)
  expect_length(gallery_widget(g0)$x$ouroboros$actions[[1]]$items[[1]]$actions, 0)
})

test_that("point groups and formulas are written as HTML", {
  expect_equal(.html_point_group("D6h"), "D<sub>6h</sub>")
  expect_equal(.html_point_group("Coov"), "C<sub>&infin;v</sub>")
  expect_equal(.html_point_group("Td"), "T<sub>d</sub>")
  expect_equal(.html_formula("C6H6"), "C<sub>6</sub>H<sub>6</sub>")
})

test_that("library galleries have an introduction above the viewer", {
  html <- function(g) as.character(htmltools::renderTags(g)$html)
  expect_match(html(NGLVieweR_library(names = "water")), "<h2>Molecule library</h2>", fixed = TRUE)
  expect_match(html(NGLVieweR_library("biomolecules", category = "nucleobases")),
               "Nucleobases and amino acids", fixed = TRUE)
  expect_false(grepl("ouroboros-intro", html(NGLVieweR_library(names = "water", intro = FALSE))))
  expect_match(html(NGLVieweR_library(names = "water", intro = "<p>Mine</p>")), "<p>Mine</p>", fixed = TRUE)
  # a library read from a file has no introduction of its own
  f <- withr::local_tempfile(fileext = ".sdf")
  write_molecule_library(list(water = water()), f)
  expect_false(grepl("ouroboros-intro", html(NGLVieweR_library(f))))
  # the set is kept when a library is subset
  expect_identical(attr(molecule_library("biomolecules")[1:3], "set"), "biomolecules")
})

test_that("the library viewer is 90 % wide with a fixed aspect, and labelled", {
  g <- NGLVieweR_library(names = c("water", "benzene"))
  w <- gallery_widget(g)
  expect_identical(w$width, "90%")
  expect_equal(w$x$ouroboros$aspect, 960 / 500)
  items <- w$x$ouroboros$actions[[1]]$items
  expect_identical(items[[2]]$label, "Benzene (C<sub>6</sub>H<sub>6</sub>)")
  expect_match(as.character(htmltools::renderTags(g)$html), "max-width: 90%", fixed = TRUE)
  # in the browser: the label of the start item, the height from the aspect
  res <- run_hook(w)
  expect_identical(res$label$html, "Water (H<sub>2</sub>O)")
  expect_identical(res$elStyle$height, "auto")
  expect_equal(as.numeric(res$elStyle$aspectRatio), 960 / 500)
  w0 <- gallery_widget(NGLVieweR_gallery(list(a = NGLVieweR_mole(water()))))
  expect_null(run_hook(w0)$label)
  expect_null(w0$x$ouroboros$aspect)
  expect_error(NGLVieweR_gallery(list(a = NGLVieweR_mole(water())), aspect = -1), "positive")
})
