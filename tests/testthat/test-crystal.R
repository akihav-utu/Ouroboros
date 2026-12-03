cod_file <- function(id) system.file("extdata", "cod", paste0(id, ".cif"), package = "Ouroboros")

toy_cif <- function() c(
  "#\\#CIF_1.1", "data_first", "_cell_length_a 10", "_cell_length_b 10(1)",
  "_cell_length_c 10.0", "_cell_angle_alpha 90", "_cell_angle_beta 90",
  "_cell_angle_gamma 90", "_chemical_name_common 'it''s a test'  # comment",
  "_symmetry_space_group_name_H-M 'P 1'",
  "_publ_section_title", ";", "A text field with loop_ and _tags inside", ";",
  "loop_", "_atom_site_label", "_atom_site_type_symbol", "_atom_site_fract_x",
  "_atom_site_fract_y", "_atom_site_fract_z", "_atom_site_occupancy",
  "_atom_site_disorder_group", "_atom_site_calc_flag",
  "C1 C 0.10 0.10 0.10 1 . d", "O1 O 0.22 0.10 0.10 0.6 1 d",
  "O2 O 0.10 0.22 0.10 0.4 2 d", "Q1 C 0.5 0.5 0.5 1 . dum",
  "data_second", "_cell_length_a 5", "_cell_length_b 5", "_cell_length_c 5",
  "loop_", "_atom_site_label", "_atom_site_fract_x", "_atom_site_fract_y",
  "_atom_site_fract_z", "Na1 0 0 0")

test_that("the CIF parser reads items, quotes, text fields, loops and blocks", {
  b <- .cif_parse(toy_cif())
  expect_identical(names(b), c("first", "second"))
  expect_identical(.cif_item(b$first, "_chemical_name_common"), "it''s a test")
  expect_match(.cif_item(b$first, "_publ_section_title"), "loop_ and _tags")
  expect_identical(nrow(.cif_loop(b$first, "_atom_site_label")), 4L)
  expect_identical(.cif_item(b$first, "_cell_length_b"), "10(1)")
})

test_that("symmetry operators are parsed", {
  o <- .symop_parse("-y,x-y,z+1/3")
  expect_equal(o$R, rbind(c(0, -1, 0), c(1, -1, 0), c(0, 0, 1)))
  expect_equal(o$t, c(0, 0, 1 / 3))
  o <- .symop_parse("1/2+x, -X+y ,0.25-z")
  expect_equal(o$R, rbind(c(1, 0, 0), c(-1, 1, 0), c(0, 0, -1)))
  expect_equal(o$t, c(0.5, 0, 0.25))
  expect_error(.symop_parse("x,y"), "symmetry operator")
})

test_that("read_cif handles disorder, dummy atoms, P1 without operators and blocks", {
  m <- read_cif(toy_cif(), expand = "cell")
  expect_identical(m$label, c("C1", "O1"))             # group 2 and dummy dropped
  expect_equal(m$occupancy, c(1, 0.6))
  expect_equal(m$x, c(1, 2.2))
  expect_identical(attr(m, "title"), "it''s a test")
  expect_identical(nrow(read_cif(toy_cif(), expand = "cell", disorder = "all")), 3L)
  expect_identical(read_cif(toy_cif(), block = "second", expand = "asymmetric")$symbol, "Na")
  expect_error(read_cif(toy_cif(), block = 3), "not found")
  no_ops <- sub("'P 1'", "'P 21/c'", toy_cif())
  if (isTRUE(reticulate::py_module_available("spglib"))) {
    expect_identical(length(attr(read_cif(no_ops, expand = "cell"), "cell")$symops), 4L)
  } else {
    expect_error(read_cif(no_ops), "spglib")
  }
  expect_error(read_cif("data_x\n_atom_site.Cartn_x 1\n_cell_length_a 1"), "read_structure")
})

test_that("COD molecular crystals: asymmetric unit, cell and whole molecules", {
  bz <- read_cif(cod_file("2100348"))
  ce <- attr(bz, "cell")
  expect_identical(ce$spacegroup, "P b c a")
  expect_identical(length(ce$symops), 8L)
  expect_equal(ce$volume, 448.4, tolerance = 1e-3)
  expect_identical(nrow(read_cif(cod_file("2100348"), expand = "asymmetric")), 6L)
  expect_identical(nrow(bz), 48L)
  expect_identical(as.vector(table(bz$molecule)), rep(12L, 4))
  expect_identical(lengths(molecule_fragments(bz)), rep(12L, 4))
  asp <- read_cif(cod_file("1516479"))
  expect_identical(attr(asp, "cell")$spacegroup_number, 14L)
  expect_identical(as.vector(table(asp$molecule)), rep(21L, 4))
  expect_identical(attr(asp, "properties")$cod_id, "1516479")
  # molecule centres lie in the cell
  L <- attr(asp, "cell")$vectors
  cen <- t(sapply(split(seq_len(nrow(asp)), asp$molecule), function(i)
    colMeans(as.matrix(asp[i, c("x", "y", "z")]))))
  fc <- cen %*% solve(L)
  expect_true(all(fc > -1e-6 & fc < 1))
  big <- read_cif(cod_file("1516479"), cells = c(2, 1, 2))
  expect_identical(nrow(big), 4L * 84L)
  expect_identical(max(big$molecule), 16L)
})

test_that("COD networks: quartz and rock salt", {
  expect_message(q <- read_cif(cod_file("1526860")), "extended network")
  expect_identical(attr(q, "cell")$spacegroup, "P 31 2 1")
  expect_identical(as.vector(table(q$symbol)[c("Si", "O")]), c(3L, 6L))
  n <- suppressMessages(read_cif(cod_file("1000041"), expand = "cell"))
  expect_identical(length(attr(n, "cell")$symops), 192L)
  expect_identical(as.vector(table(n$symbol)[c("Na", "Cl")]), c(4L, 4L))
  X <- as.matrix(n[, c("x", "y", "z")])
  d <- as.matrix(stats::dist(X))
  expect_equal(min(d[d > 0]), 2.81, tolerance = 1e-6)
})

test_that("crystals are written to PDB with CRYST1 and shown with the unit cell", {
  bz <- read_cif(cod_file("2100348"))
  pdb <- write_pdb(bz)
  expect_match(pdb, "CRYST1    7.287    9.200    6.688  90.00  90.00  90.00 P 1           1",
               fixed = TRUE)
  expect_match(pdb, "HETATM   48 .{5}MOL A   4", perl = TRUE)
  expect_match(write_pdb(read_cif(cod_file("2100348"), expand = "asymmetric")), "P b c a")
  expect_identical(nrow(as_molecule(cod_file("2100348"))), 48L)
  w <- NGLVieweR_crystal(bz, color = "residueindex")
  expect_s3_class(w, "htmlwidget")
  expect_true(any(grepl("unitcell", unlist(w$x))))
  expect_error(NGLVieweR_crystal(water()), "no unit cell")
})

test_that("molecules from crystals have the right InChI", {
  skip_if_no_rdkit()
  asp <- read_cif(cod_file("1516479"))
  keys <- vapply(split(seq_len(nrow(asp)), asp$molecule),
                 function(i) molecule_inchi(asp[i, ], key = TRUE), "")
  expect_identical(unique(keys), "BSYNRYMUTXBXSQ-UHFFFAOYSA-N")    # aspirin
})

test_that("cod_cif checks the ID", {
  expect_error(cod_cif("123"), "7 digits")
  expect_error(cod_search(), "give text")
})

test_that("COD download and search (online)", {
  skip_if_no_service("https://www.crystallography.net/cod/1000041.cif", "COD")
  n <- suppressMessages(cod_crystal(1000041, expand = "cell"))
  expect_identical(nrow(n), 8L)
  s <- cod_search(elements = c("Na", "Cl"), strict = TRUE, max = 5)
  expect_true("1000041" %in% s$file)
  expect_identical(s$formula[s$file == "1000041"], "Cl Na")
  expect_lte(nrow(s), 5L)
})

test_that("graphite and diamond: carbon networks with the right distances", {
  for (id in c("9011577", "9011997")) {
    m <- suppressMessages(read_cif(cod_file(id), expand = "cell"))
    L <- attr(m, "cell")$vectors
    X <- as.matrix(m[, c("x", "y", "z")])
    d <- unlist(lapply(as.data.frame(t(expand.grid(-1:1, -1:1, -1:1))), function(s) {
      Y <- X + matrix(drop(s %*% L), nrow(X), 3, byrow = TRUE)
      D <- as.matrix(stats::dist(rbind(X, Y)))[seq_len(nrow(X)), nrow(X) + seq_len(nrow(X))]
      D[D > 1e-6]
    }))
    if (id == "9011577") {
      expect_identical(nrow(m), 4L)
      expect_equal(min(d), 1.4226, tolerance = 1e-3)          # in-plane C-C
      expect_true(any(abs(d - 3.3555) < 1e-3))               # layer spacing c/2
    } else {
      expect_identical(nrow(m), 8L)
      expect_equal(min(d), 1.5446, tolerance = 1e-3)          # sp3 C-C
    }
    expect_true(isTRUE(attr(suppressMessages(read_cif(cod_file(id))), "cell")$network))
  }
})

test_that("symmetry operators from the space-group symbol (spglib)", {
  skip_if_not(isTRUE(reticulate::py_module_available("spglib")), "spglib not available")
  key <- function(ops) unname(sort(vapply(ops, function(o) {
    p <- .symop_parse(o)
    paste(c(p$R, round((p$t - floor(p$t + 1e-8)) * 24)), collapse = ",")
  }, "")))
  for (id in c("1516479", "1000041", "9011577", "9011997")) {
    ce <- attr(suppressMessages(read_cif(cod_file(id), expand = "cell")), "cell")
    expect_identical(key(.symops_spglib(ce$hall, NULL)), key(ce$symops), label = id)
    expect_identical(key(.symops_spglib(NULL, ce$spacegroup)), key(ce$symops), label = id)
  }
  lines <- readLines(cod_file("1516479"))
  i <- grep("_symmetry_equiv_pos_as_xyz", lines)
  j <- grep("^loop_", lines)
  j <- j[j > i][1]
  a <- read_cif(lines[-((i - 1):(j - 1))])
  expect_identical(nrow(a), 84L)
  expect_identical(as.vector(table(a$molecule)), rep(21L, 4))
  expect_identical(.symop_string(diag(3), c(0.5, 0, 2 / 3)), "x+1/2,y,z+2/3")
})

test_that("bond orders for molecular crystals", {
  skip_if_no_rdkit()
  asp <- read_cif(cod_file("1516479"))
  g <- guess_bond_orders(asp, by = asp$molecule)
  b <- attr(g, "bonds")
  expect_identical(nrow(b), 84L)
  expect_identical(sum(b$order == 2L), 20L)                 # 5 per aspirin
  expect_true(all(attr(g, "properties")$bond_orders))
  pdb <- unlist(NGLVieweR_crystal(asp)$x)
  pdb <- pdb[grepl("CRYST1", pdb)][1]
  expect_identical(sum(attr(read_pdb(pdb), "bonds")$order == 2L), 20L)
  w <- read_xyz(write_xyz(smiles_molecule("C=CC#N")))
  expect_identical(sort(attr(guess_bond_orders(w), "bonds")$order), c(rep(1L, 4), 2L, 3L))
})

test_that("pyscf_cell builds periodic cells and as_molecule reads them back", {
  skip_if_no_pyscf()
  x <- suppressMessages(read_cif(cod_file("9011997"), expand = "cell"))
  cell <- pyscf_cell(x, verbose = 0L)
  expect_identical(as.integer(cell$natm), 8L)
  expect_identical(as.integer(cell$nelectron), 32L)              # GTH: 4 valence per C
  expect_equal(cell$vol * .bohr^3, attr(x, "cell")$volume, tolerance = 1e-6)
  back <- as_molecule(cell)
  expect_equal(back$x, x$x, tolerance = 1e-5)
  expect_equal(attr(back, "cell")$a, attr(x, "cell")$a, tolerance = 1e-6)
  expect_s3_class(NGLVieweR_crystal(cell), "htmlwidget")
  g <- pyscf_cell(suppressMessages(read_cif(cod_file("9011577"), expand = "cell", cells = c(1, 1, 2))),
                  verbose = 0L)
  expect_identical(as.integer(g$natm), 8L)
  expect_equal(attr(as_molecule(g), "cell")$c, 2 * 6.711, tolerance = 1e-6)
  expect_equal(attr(as_molecule(g), "cell")$gamma, 120, tolerance = 1e-6)
  expect_error(pyscf_cell(read_cif(cod_file("9011997"), expand = "asymmetric")), "asymmetric")
})

test_that("NGLVieweR_crystal: view fit, colour groups and boundary images", {
  reps <- function(w) Filter(function(r) is.list(r) && !is.null(r$type),
                             w$x$structures[[1]]$representations %||% w$x$representations)
  pdb_atoms <- function(w) {
    u <- unlist(w$x)
    length(grep("^HETATM", strsplit(u[grepl("CRYST1", u)][1], "\n")[[1]]))
  }
  u <- function(w, key) unname(unlist(w$x)[grepl(paste0("\\.", key, "[0-9]*$"), names(unlist(w$x)))])
  nacl <- suppressMessages(read_cif(cod_file("1000041"), expand = "cell"))
  w <- NGLVieweR_crystal(nacl)
  expect_identical(pdb_atoms(w), 27L)                       # rock-salt cube
  expect_equal(w$x$ouroboros$view$fit$center, rep(5.62 / 2, 3), tolerance = 1e-6)
  expect_identical(pdb_atoms(NGLVieweR_crystal(nacl, boundary = FALSE)), 8L)
  g <- suppressMessages(read_cif(cod_file("9011577"), expand = "cell", cells = c(2, 2, 1)))
  sl <- .crystal_sublattice(g, attr(g, "cell")$vectors * attr(g, "cell")$cells)
  expect_identical(as.vector(table(sl, g$label)[cbind(sl[1:2], match(g$label[1:2], unique(g$label)))]),
                   c(8L, 8L))
  expect_true(all(rowSums(table(sl, g$label) > 0) == 1))   # sublattice = site
  wg <- NGLVieweR_crystal(g)
  expect_identical(sum(u(wg, "type") == "ball+stick"), 1L)  # one rep: bonds between sublattices
  expect_true("bfactor" %in% u(wg, "colorScheme"))
  expect_true(all(c("#909090", "#E69F00") %in% u(wg, "colorScale")))
  pdb <- strsplit(unlist(wg$x)[grepl("CRYST1", unlist(wg$x))][1], "\n")[[1]]
  het <- grep("^HETATM", pdb, value = TRUE)
  expect_setequal(as.numeric(substr(het, 61, 66)), c(1, 2))
  expect_gt(length(grep("^CONECT", pdb)), 20)
  d <- suppressMessages(read_cif(cod_file("9011997"), expand = "cell"))
  expect_identical(as.vector(table(.crystal_sublattice(d, attr(d, "cell")$vectors))), c(4L, 4L))
  tri <- molecule(c("C", "C", "C"), x = c(5, 6.5, 5.75), y = c(5, 5, 6.3), z = 5)
  expect_null(.crystal_sublattice(tri, diag(3) * 20))      # odd ring: not bipartite
  bz <- read_cif(cod_file("2100348"), cells = c(2, 1, 1))
  wb <- NGLVieweR_crystal(bz, bond_orders = FALSE)
  expect_identical(sum(u(wb, "colorScheme") == "element"), 4L)   # 4 molecule classes
  expect_identical(NGLVieweR_crystal(bz, color = "element", bond_orders = FALSE)$x$ouroboros$view$fit$fill, 0.9)
})

test_that("the unit cell of a supercell is on the side nearer the viewer", {
  # NGL's camera is on the negative z axis, so nearer = smaller view-z
  depth <- function(m) {
    w <- NGLVieweR_crystal(m)
    w <- w$preRenderHook(w)
    B <- matrix(w$x$ouroboros$view$basis, 4)[1:3, 1:3]
    ce <- attr(m, "cell")
    c(cell = sum(colSums(ce$vectors) / 2 * B[, 3]),
      super = sum(colSums(ce$vectors * ce$cells) / 2 * B[, 3]))
  }
  gr <- suppressMessages(read_cif(cod_file("9011577"), expand = "cell", cells = c(4, 4, 2)))
  bz <- read_cif(cod_file("2100348"), cells = c(2, 2, 1))
  for (m in list(gr, bz)) {
    d <- depth(m)
    expect_lt(d[["cell"]], d[["super"]])
  }
})

test_that("primitive cells of centred lattices", {
  nn <- function(m) {
    L <- attr(m, "cell")$vectors
    X <- as.matrix(m[c("x", "y", "z")])
    sh <- as.matrix(expand.grid(-1:1, -1:1, -1:1)) %*% L
    min(unlist(lapply(seq_len(nrow(X)), function(i) lapply(seq_len(nrow(X)), function(j) {
      r <- sqrt(rowSums(sweep(sh, 2, X[j, ] - X[i, ], "+")^2)); r[r > 1e-6]
    }))))
  }
  for (id in c("9011997", "9011998", "9008463", "1000041")) {
    m <- suppressMessages(read_cif(cod_file(id), expand = "cell"))
    p <- primitive_cell(m)
    ce <- attr(p, "cell")
    expect_equal(nrow(p), nrow(m) / 4)
    expect_equal(ce$volume, attr(m, "cell")$volume / 4)
    expect_equal(c(ce$alpha, ce$beta, ce$gamma), c(60, 60, 60))
    expect_equal(nn(p), nn(m), tolerance = 1e-8)
    expect_true(ce$primitive)
    expect_equal(sort(unique(p$symbol)), sort(unique(m$symbol)))
  }
  # PDB orientation: a along x, b in the xy plane
  L <- attr(primitive_cell(cod_file("9011997")), "cell")$vectors
  expect_equal(L[1, 2:3], c(0, 0))
  expect_equal(L[2, 3], 0)
  # primitive lattices are returned unchanged; supercells are refused
  qz <- suppressMessages(read_cif(cod_file("1526860"), expand = "cell"))
  expect_identical(primitive_cell(qz), qz)
  expect_error(primitive_cell(suppressMessages(read_cif(cod_file("9011997"), expand = "cell",
                                                         cells = 2))), "one unit cell")
})

test_that("dope_crystal substitutes dopants and the viewer highlights them", {
  si <- suppressMessages(read_cif(cod_file("9011998"), expand = "cell", cells = c(2, 2, 2)))
  d <- dope_crystal(si, "P", host = "Si")
  expect_equal(as.vector(table(d$symbol)[c("P", "Si")]), c(1, 63))
  dop <- attr(d, "properties")$dopants
  expect_equal(dop$host, "Si")
  centre <- colSums(attr(si, "cell")$vectors * 2) / 2
  dist <- sqrt(rowSums(sweep(as.matrix(si[c("x", "y", "z")]), 2, centre)^2))
  expect_equal(dist[dop$row], min(dist))
  expect_identical(attr(d, "properties")$formula, "PSi63")
  expect_match(attr(d, "title"), "P-doped")
  d2 <- dope_crystal(d, "B", sites = c(1, 2))
  expect_equal(nrow(attr(d2, "properties")$dopants), 3)
  expect_error(dope_crystal(si, "Xx"), "unknown dopant")
  expect_error(dope_crystal(si, "P", host = "Ge"), "no Ge atoms")
  expect_error(dope_crystal(si, "P", sites = 999), "distinct rows")
  w <- NGLVieweR_crystal(d)
  ar <- w$x$structures[[1]]$addRepresentation
  k <- which(unlist(ar$type) == "spacefill")
  expect_length(k, 1)
  # the dopant (row in the crystal) is one atom in the highlight selection
  expect_match(ar$values[[k]]$sele, "^@[0-9]+$")
  expect_length(which(unlist(ar$type) == "spacefill"), 1)
  w0 <- NGLVieweR_crystal(si)
  expect_false("spacefill" %in% unlist(w0$x$structures[[1]]$addRepresentation$type))
})

test_that("primitive_cell agrees with spglib's primitive cell", {
  skip_if_not_installed("reticulate")
  skip_if_not(isTRUE(reticulate::py_module_available("spglib")), "spglib not available")
  spglib <- reticulate::import("spglib")
  for (id in c("9011997", "1000041", "9008463")) {
    m <- suppressMessages(read_cif(cod_file(id), expand = "cell"))
    L <- attr(m, "cell")$vectors
    f <- as.matrix(m[c("x", "y", "z")]) %*% solve(L)
    z <- match(m$symbol, unique(m$symbol))
    prim <- spglib$find_primitive(reticulate::tuple(L, f, as.integer(z)))
    p <- primitive_cell(m)
    expect_equal(abs(det(prim[[1]])), attr(p, "cell")$volume, tolerance = 1e-8)
    expect_equal(length(prim[[3]]), nrow(p))
    expect_equal(sort(sqrt(rowSums(prim[[1]]^2))),
                 sort(c(attr(p, "cell")$a, attr(p, "cell")$b, attr(p, "cell")$c)),
                 tolerance = 1e-8)
  }
})
