gfp <- function() read_structure(test_path("fixtures", "1ema_chromophore.pdb"))
stp2 <- function() read_structure(test_path("fixtures", "1stp.pdb"))
use_ccd_fixtures <- function() {
  for (id in c("BTN", "CRO", "MSE")) {
    assign(id, .parse_chem_comp(readLines(test_path("fixtures", paste0(id, ".cif")))),
           envir = .ccd_cache)
  }
}
skip_if_no_module <- function(m) {
  skip_if_not_installed("reticulate")
  skip_if_not(isTRUE(tryCatch(reticulate::py_module_available(m), error = function(e) FALSE)),
              paste("Python module", m, "not available"))
}
bond_lengths <- function(m) {
  b <- attr(m, "bonds"); xyz <- as.matrix(m[c("x", "y", "z")])
  sqrt(rowSums((xyz[b$from, ] - xyz[b$to, ])^2))
}

test_that("a ligand bonded into the chain is capped at its links", {
  use_ccd_fixtures()
  cro <- binding_site(gfp(), "CRO", cutoff = 0, deprotonate = "OH")
  expect_identical(nrow(attr(cro, "residues")), 0L)
  expect_identical(attr(cro, "charge"), -1L)                  # phenolate
  expect_identical(.hill_formula(cro$symbol), "C15H16N3O4")
  expect_identical(sum(cro$part == "cap"), 2L)                # N1-H and C3-H links
  expect_true(all(bond_lengths(cro) > 0.9 & bond_lengths(cro) < 1.9))
  expect_identical(cro$formal_charge[cro$atom == "OH"], -1L)
  expect_false("HOH" %in% cro$atom)
  expect_output(print(cro), "0 residues")
  expect_warning(binding_site(gfp(), "CRO", cutoff = 0, deprotonate = "C1"), "no hydrogen")
})

test_that("cap = \"CH3\" gives acetyl and N-methylamide caps", {
  use_ccd_fixtures()
  m <- binding_site(gfp(), "CRO", cutoff = 0, deprotonate = "OH", cap = "CH3")
  expect_identical(nrow(m), 48L)
  expect_identical(attr(m, "cap_residues"), c("A:64", "A:68"))
  cap <- m[m$part == "cap", ]
  expect_setequal(paste(cap$resno, cap$atom)[cap$symbol != "H"],
                  c("64 CA", "64 C", "64 O", "68 N", "68 CA"))
  # every carbon has four bonds or is sp2; check valences through the bonds
  b <- attr(m, "bonds")
  val <- tabulate(rep(c(b$from, b$to), c(b$order, b$order)), nrow(m))
  expect_true(all(val[m$symbol == "C"] == 4L))
  expect_true(all(val[m$symbol == "H"] == 1L))
  expect_true(all(bond_lengths(m) > 0.9 & bond_lengths(m) < 1.9))
})

test_that("histidine = \"auto\" protonates ND1 when it faces an acceptor", {
  use_ccd_fixtures()
  site <- binding_site(gfp(), "CRO", cutoff = 4, deprotonate = "OH")
  his <- site[site$resname == "HIS" & site$resno == 148, ]
  expect_true("HD1" %in% his$atom)                    # H-bond to the phenolate
  expect_false("HE2" %in% his$atom)
  hie <- binding_site(gfp(), "CRO", cutoff = 4, deprotonate = "OH", histidine = "HIE")
  expect_true("HE2" %in% hie$atom[hie$resname == "HIS" & hie$resno == 148])
  expect_identical(.his_auto("none", NULL), "HIE")
})

test_that("site_fragments separates ligand and residues", {
  use_ccd_fixtures()
  site <- suppressMessages(binding_site(stp2(), "BTN", cutoff = 4))
  fr <- site_fragments(site)
  expect_identical(names(fr)[1], "ligand")
  expect_identical(length(fr), nrow(attr(site, "residues")) + 1L)
  expect_identical(attr(fr$ligand, "charge"), -1L)
  expect_identical(attr(fr[["ASP128:A"]], "charge"), -1L)
  # chain segments are cut: Gly48 alone has caps on both ends
  g48 <- fr[["GLY48:A"]]
  expect_identical(sum(g48$part == "cap"), 2L)
  expect_true(all(vapply(fr, function(f) all(bond_lengths(f) > 0.9), TRUE)))
  # hydrogens are those of the site
  s27 <- fr[["SER27:A"]]
  hg <- site[site$resno == 27 & site$atom == "HG", c("x", "y", "z")]
  expect_equal(unlist(s27[s27$atom == "HG", c("x", "y", "z")]), unlist(hg))
  expect_error(site_fragments(water()), "binding_site")
})

test_that("the potential of point charges on a cube grid is a direct sum", {
  cube <- read_cube(toy_cube_text())
  ch <- data.frame(x = c(0, 1.5), y = c(0, 0.2), z = c(2, -1), charge = c(1, -0.5))
  v <- .point_potential(cube, ch)
  i <- 2; j <- 3; k <- 4
  p <- cube$origin + (i - 1) * cube$axes[1, ] + (j - 1) * cube$axes[2, ] + (k - 1) * cube$axes[3, ]
  q <- as.matrix(ch[c("x", "y", "z")]) / .BOHR
  expect_equal(v$data[i, j, k], sum(ch$charge / sqrt(colSums((t(q) - p)^2))))
  expect_identical(dim(v$data), dim(cube$data))
})

test_that("addPointCharges adds spheres coloured by charge", {
  ch <- data.frame(x = 1:3, y = 0, z = 0, charge = c(-0.8, 0.1, 0.6))
  w <- NGLVieweR_mole(water()) |> addPointCharges(ch, min_charge = 0.3)
  act <- w$x$ouroboros$actions[[1]]
  expect_identical(act$type, "structure")
  expect_identical(act$representations[[1]]$type, "spacefill")
  expect_identical(sum(grepl("^HETATM", strsplit(act$data, "\n")[[1]])), 2L)
  expect_error(addPointCharges(w, ch, min_charge = 2), "no charges")
})

test_that("addBindingSite colours residues by values", {
  use_ccd_fixtures()
  site <- suppressMessages(binding_site(stp2(), "BTN", cutoff = 4))
  r <- attr(site, "residues")
  v <- stats::setNames(c(-20, 30), c("SER27:A", "ASP128:A"))
  w <- NGLVieweR_structure(stp2()) |> addBindingSite(site, values = v, labels = FALSE,
                                                    contacts = FALSE, limits = c(-20, 20))
  reps <- w$x$structures[[1]]$addRepresentation
  col <- vapply(reps$values, function(p) p$color %||% "", "")
  expect_identical(sum(col == "lightgrey"), nrow(r) - 2L)
  expect_identical(col[grepl("^\\(27:A\\)", vapply(reps$values, function(p) p$sele %||% "", ""))],
                   "#2166AC")
})

test_that("protein_charges gives integer residue charges (OpenMM ff14SB)", {
  skip_if_no_module("openmm")
  use_ccd_fixtures()
  mm <- suppressMessages(protein_charges(stp2()))
  tot <- tapply(mm$charge, paste(mm$chain, mm$resno), sum)
  expect_true(all(abs(tot - round(tot)) < 1e-6))
  expect_equal(attr(mm, "total"), round(attr(mm, "total")))
  expect_identical(attr(mm, "uncharged"), "BTN A:300")
  expect_identical(mm$resname[1], "NALA")
  site <- suppressMessages(binding_site(stp2(), "BTN", cutoff = 4))
  ex <- suppressMessages(protein_charges(stp2(), exclude = site))
  expect_true(all(c("A:27", "A:128") %in% attr(ex, "excluded")))
  expect_false(any(paste(ex$chain, ex$resno, sep = ":") %in% attr(ex, "excluded")))
  expect_true(length(attr(ex, "explicit_h")) > 0)
  expect_true(any(grepl("^H", ex$atom)))
  ua <- suppressMessages(protein_charges(stp2(), exclude = site, explicit_h = 0))
  expect_equal(attr(ua, "total"), attr(ex, "total"))
  expect_false(any(grepl("^H", ua$atom)))
  # selenomethionine as methionine; His148 of GFP as HID
  g <- suppressMessages(protein_charges(gfp()))
  expect_true(all(c("MET", "HID") %in% g$resname))
  expect_true("SD" %in% g$atom[g$resname == "MET"])
})

test_that("interaction_energies runs a counterpoise-corrected scan", {
  skip_if_no_pyscf()
  use_ccd_fixtures()
  site <- suppressMessages(binding_site(stp2(), "BTN", cutoff = 4))
  ie <- interaction_energies(site, residues = "SER27:A", xc = "hf", basis = "sto-3g",
                             dispersion = "none", verbose = FALSE)
  expect_identical(ie$residue, "SER27:A")
  expect_lt(ie$e_int, 0)                         # H-bond to the ureido O
  expect_identical(ie$e_disp, 0)
  expect_match(attr(ie, "method"), "counterpoise")
  raw <- interaction_energies(site, residues = 27, xc = "hf", basis = "sto-3g",
                              dispersion = "none", counterpoise = FALSE, verbose = FALSE)
  expect_lt(raw$e_int, ie$e_int)                 # BSSE makes it too attractive
  expect_error(interaction_energies(site, residues = "XYZ1:A", dispersion = "none"), "none of")
  skip_if_no_module("dftd4")
  d4 <- interaction_energies(site, residues = 27, xc = "hf", basis = "sto-3g", verbose = FALSE)
  expect_lt(d4$e_disp, 0)
  expect_equal(d4$e_scf, ie$e_scf, tolerance = 1e-6)
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot_interactions(d4), "ggplot")
})

test_that("excitation densities: zero trace and the transition dipole", {
  skip_if_no_pyscf()
  mol <- RPySCF::gto_M(atom = as_atom(read_sdf(c("formaldehyde", "", "",
    "  4  3  0     0  0  0  0  0  0999 V2000",
    "    0.0000    0.0000    0.6050 O   0  0  0  0  0  0  0  0  0  0  0  0",
    "    0.0000    0.0000   -0.6050 C   0  0  0  0  0  0  0  0  0  0  0  0",
    "    0.0000    0.9430   -1.1960 H   0  0  0  0  0  0  0  0  0  0  0  0",
    "    0.0000   -0.9430   -1.1960 H   0  0  0  0  0  0  0  0  0  0  0  0",
    "  1  2  2  0", "  2  3  1  0", "  2  4  1  0", "M  END", "$$$$"))),
    basis = "sto-3g", verbose = 0L)
  mf <- RPySCF::scf_RHF(mol); invisible(mf$kernel())
  td <- mf$TDA(); td$nstates <- 3L; invisible(td$kernel())
  s <- mol$intor_symmetric("int1e_ovlp")
  r <- mol$intor_symmetric("int1e_r")
  tdip <- as.matrix(td$transition_dipole())
  for (st in 1:3) {
    d <- excitation_density(td, st, "difference")
    expect_lt(abs(sum(d * s)), 1e-10)
    t <- excitation_density(td, st, "transition")
    mu <- -vapply(1:3, function(k) sum(t * r[k, , ]), 0)
    expect_equal(abs(mu), abs(tdip[st, ]), tolerance = 1e-6)
  }
  w <- NGLVieweR_mole(mf) |> addExcitationDensity(td, state = 1, nx = 20, ny = 20, nz = 20)
  expect_equal(attr(w, "energy_ev"), as.vector(td$e)[1] * .HARTREE2EV)
  expect_identical(w$x$ouroboros$actions[[1]]$type, "volume")
  expect_error(excitation_density(td, 9), "'state'")
})
