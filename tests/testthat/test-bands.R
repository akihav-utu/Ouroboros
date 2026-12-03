cod_cif_file <- function(id) system.file("extdata", "cod", paste0(id, ".cif"), package = "Ouroboros")

test_that("kpath recognises lattices and builds the standard paths", {
  si <- primitive_cell(read_cif(cod_cif_file("9011998"), expand = "cell"))
  a <- attr(read_cif(cod_cif_file("9011998"), expand = "cell"), "cell")$a
  p <- kpath(si, npoints = 80)
  expect_identical(attr(p, "lattice"), "fcc")
  tk <- attr(p, "ticks")
  expect_identical(tk$label, c("L", "\u0393", "X", "W", "K", "\u0393"))
  # |Gamma-X| = 2 pi / a and |Gamma-L| = sqrt(3) pi / a for fcc
  expect_equal(diff(tk$distance[2:3]), 2 * pi / a, tolerance = 1e-10)
  expect_equal(diff(tk$distance[1:2]), sqrt(3) * pi / a, tolerance = 1e-10)
  expect_equal(max(p$distance), tk$distance[nrow(tk)])
  expect_false(any(duplicated(round(p$distance, 12))))
  expect_lt(abs(nrow(p) - 80), 10)
  # Cartesian k consistent with the distances along each segment
  k <- as.matrix(p[c("kx", "ky", "kz")])
  steps <- sqrt(rowSums(diff(k)^2))
  expect_equal(sum(steps), max(p$distance), tolerance = 1e-10)
  # a jump gives a combined label
  pj <- kpath(si, path = c("G", "X", "U", "|", "K", "G"))
  expect_identical(attr(pj, "ticks")$label, c("\u0393", "X", "U|K", "\u0393"))
  # other lattices
  gr <- suppressMessages(read_cif(cod_cif_file("9011577"), expand = "cell"))
  expect_identical(attr(kpath(gr), "lattice"), "hexagonal")
  cub <- molecule("Po", 0, 0, 0)
  attr(cub, "cell") <- list(a = 3, b = 3, c = 3, alpha = 90, beta = 90, gamma = 90,
                            vectors = diag(3) * 3, cells = c(1L, 1L, 1L))
  expect_identical(attr(kpath(cub), "lattice"), "cubic")
  bcc <- cub
  attr(bcc, "cell")$vectors <- rbind(c(-1, 1, 1), c(1, -1, 1), c(1, 1, -1)) * 1.5
  expect_identical(attr(kpath(bcc), "lattice"), "bcc")
  # errors
  asp <- read_cif(cod_cif_file("1516479"))
  expect_error(kpath(asp), "not recognised")
  expect_error(kpath(si, path = c("G", "Q")), "unknown point")
  own <- kpath(asp, path = c("G", "Y"), points = list(G = c(0, 0, 0), Y = c(0, 1/2, 0)))
  expect_identical(attr(own, "ticks")$label, c("\u0393", "Y"))
})

test_that("band and DOS plots work on band data (static and interactive)", {
  skip_if_not_installed("ggplot2")
  si <- primitive_cell(read_cif(cod_cif_file("9011998"), expand = "cell"))
  p <- kpath(si, npoints = 40)
  # free-electron-like toy bands: 6 bands, the lowest 4 occupied
  b <- do.call(rbind, lapply(1:6, function(n) data.frame(
    distance = p$distance, k = seq_len(nrow(p)), band = n,
    energy = -12 + 3 * n + cos(p$distance * n), occupied = n <= 4)))
  attr(b, "ticks") <- attr(p, "ticks")
  attr(b, "reference") <- "valence-band maximum"
  e <- seq(-12, 8, length.out = 200)
  d <- data.frame(energy = e, dos = exp(-(e + 4)^2 / 8), states = cumsum(exp(-(e + 4)^2 / 8)))
  attr(d, "reference") <- "valence-band maximum"
  g <- plot_band_structure(b, interactive = FALSE)
  expect_s3_class(g, "ggplot")
  pair <- plot_band_structure(b, d, interactive = FALSE)
  expect_s3_class(pair, "ouroboros_plot_pair")
  f <- tempfile(fileext = ".png")
  grDevices::png(f)
  print(pair)
  grDevices::dev.off()
  expect_gt(file.size(f), 1000)
  expect_s3_class(plot_dos(d, interactive = FALSE), "ggplot")
  skip_if_not_installed("plotly")
  w <- plot_band_structure(b, d, interactive = TRUE)
  expect_s3_class(w, "plotly")
  la <- w$x$layoutAttrs[[length(w$x$layoutAttrs)]]
  ann <- vapply(la$annotations, `[[`, "", "text")
  expect_true(any(grepl("Band structure", ann)) && any(grepl("Density of states", ann)))
  # no plot title over the panel titles (it was the DOS title, in the top margin)
  expect_identical(la$title$text, "")
  built <- plotly::plotly_build(w)
  expect_false(isTRUE(nzchar(built$x$layout$title$text)))
  w1 <- plot_band_structure(b, interactive = TRUE)
  expect_false(isTRUE(nzchar(plotly::plotly_build(w1)$x$layout$title$text)))
})

test_that("band_structure and density_of_states from a PySCF k-point calculation", {
  skip_if_no_pyscf()
  si <- primitive_cell(read_cif(cod_cif_file("9011998"), expand = "cell"))
  cell <- pyscf_cell(si, basis = "gth-szv", pseudo = "gth-pade", verbose = 0L)
  mf <- RPySCF::pyscf_import("pbc.dft")$KRKS(cell, cell$make_kpts(c(2L, 2L, 2L)))
  mf$xc <- "lda,vwn"
  mf$kernel()
  bands <- band_structure(mf, kpath(si, npoints = 20))
  expect_identical(attr(bands, "nocc"), 4L)
  expect_identical(attr(bands, "reference"), "valence-band maximum")
  expect_equal(length(unique(bands$band)), cell$nao)
  expect_lte(max(bands$energy[bands$occupied]), 1e-8)
  expect_gt(attr(bands, "gap")$gap, 0)
  expect_gte(attr(bands, "gap")$direct, attr(bands, "gap")$gap)
  d <- density_of_states(mf, sigma = 0.3, reference = attr(bands, "reference_Eh"))
  expect_equal(approx(d$energy, d$states, xout = 0)$y, 8, tolerance = 0.05)
  expect_identical(attr(d, "nk"), 8L)
})

test_that("eos_fit recovers Birch-Murnaghan parameters; plot_eos and scale_cell", {
  bm <- function(V, E0, V0, B0, Bp) {
    x <- (V0 / V)^(2/3)
    E0 + 9 * V0 * B0 / 16 * ((x - 1)^3 * Bp + (x - 1)^2 * (6 - 4 * x))
  }
  V <- seq(37, 47, length.out = 8)
  E <- bm(V, -7.86, 42, 0.02, 4.2)
  f <- eos_fit(V, E, atoms = 2)
  expect_s3_class(f, "ouroboros_eos")
  expect_equal(f$V0, 42, tolerance = 1e-8)
  expect_equal(f$E0, -7.86, tolerance = 1e-10)
  expect_equal(f$B0, 0.02 * 4359.744722, tolerance = 1e-6)
  expect_equal(f$B0_prime, 4.2, tolerance = 1e-5)
  expect_equal(predict(f, V), E, tolerance = 1e-10)
  expect_output(print(f), "B0 = 87.2 GPa")
  expect_error(eos_fit(1:3, 1:3), "at least 4")
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot_eos(f, lattice = function(V) (4 * V)^(1/3), reference = 5.43,
                           interactive = FALSE), "ggplot")
  si <- primitive_cell(read_cif(cod_cif_file("9011998"), expand = "cell"))
  s <- scale_cell(si, 1.02)
  expect_equal(attr(s, "cell")$volume, attr(si, "cell")$volume * 1.02^3)
  expect_equal(as.matrix(s[c("x", "y", "z")]), as.matrix(si[c("x", "y", "z")]) * 1.02,
               ignore_attr = TRUE)
  expect_equal(attr(scale_cell(si, volume = 41), "cell")$volume, 41)
  expect_error(scale_cell(si), "either")
})

test_that("plot_band_structure draws comparison bands", {
  skip_if_not_installed("ggplot2")
  si <- primitive_cell(read_cif(cod_cif_file("9011998"), expand = "cell"))
  p <- kpath(si, npoints = 30)
  b <- data.frame(distance = p$distance, k = seq_len(nrow(p)), band = 1L,
                  energy = -cos(p$distance), occupied = TRUE)
  attr(b, "ticks") <- attr(p, "ticks")
  cmp <- data.frame(distance = p$distance, band = 1L, energy = -cos(p$distance) - 0.2)
  g <- plot_band_structure(b, range = c(-2, 2), compare = cmp, interactive = FALSE)
  expect_true(any(vapply(g$layers, function(l) identical(l$aes_params$linetype, "dashed") &&
                           identical(l$aes_params$colour, "grey55"), NA)))
})

test_that("metals: Fermi level, bands and the periodic density cube", {
  skip_if_no_pyscf()
  al <- primitive_cell(read_cif(cod_cif_file("9008460"), expand = "cell"))
  cell <- pyscf_cell(al, basis = "gth-szv", pseudo = "gth-pade", verbose = 0L)
  mf <- RPySCF::pyscf_import("pbc.dft")$KRKS(cell, cell$make_kpts(c(3L, 3L, 3L)))
  mf$xc <- "lda,vwn"
  mf <- RPySCF::pyscf_import("pbc.scf")$addons$smearing_(mf, sigma = 0.02, method = "fermi")
  mf$kernel()
  mu <- .fermi_level(mf)
  # the occupations of the SCF sum to the electrons at mu
  e <- .kpoint_energies(mf$mo_energy, 27)
  expect_equal(sum(2 * stats::plogis(-(e - mu) / 0.02)) / 27, 3, tolerance = 1e-8)
  b <- band_structure(mf, kpath(al, npoints = 20))
  expect_identical(attr(b, "reference"), "Fermi level")
  expect_null(attr(b, "gap"))
  expect_true(any(b$occupied) && any(!b$occupied))
  expect_identical(b$occupied, b$energy <= 0)
  rho <- cell_density_cube(mf)
  expect_s3_class(rho, "ouroboros_cube")
  n <- rho$n - 1L
  expect_identical(as.integer(n), as.integer(cell$mesh))
  inside <- rho$data[seq_len(n[1]), seq_len(n[2]), seq_len(n[3])]
  # the grid sum equals the electron count up to the grid resolution (this
  # minimal-basis cell has a coarse grid)
  expect_equal(sum(inside) * abs(det(rho$axes)), 3, tolerance = 0.02)
  # closed periodically: the last plane repeats the first
  expect_identical(rho$data[n[1] + 1, , ], rho$data[1, , ])
  d <- cell_density_cube(mf, reference = "atoms")
  expect_lt(abs(sum(d$data[seq_len(n[1]), seq_len(n[2]), seq_len(n[3])]) * abs(det(d$axes))),
            0.06)
  expect_match(write_cube(d), "difference density")
})

test_that("supercell, Brillouin zones and the zone viewer", {
  si <- primitive_cell(read_cif(cod_cif_file("9011998"), expand = "cell"))
  s16 <- supercell(si, 2)
  expect_equal(nrow(s16), 16)
  expect_identical(attr(s16, "cell")$cells, c(2L, 2L, 2L))
  expect_error(supercell(s16, 2), "supercell already")
  d <- dope_crystal(s16, "P")
  expect_equal(sum(d$symbol == "P"), 1)
  # fcc: truncated octahedron; corner W at sqrt(5)/2 * 2 pi / a
  bz <- brillouin_zone(si)
  expect_identical(c(nrow(bz$vertices), nrow(bz$edges), length(bz$faces)), c(24L, 36L, 14L))
  a <- attr(read_cif(cod_cif_file("9011998"), expand = "cell"), "cell")$a
  expect_equal(max(sqrt(rowSums(bz$vertices^2))), sqrt(5) / 2 * 2 * pi / a, tolerance = 1e-10)
  gr <- suppressMessages(read_cif(cod_cif_file("9011577"), expand = "cell"))
  bh <- brillouin_zone(gr)
  expect_identical(c(nrow(bh$vertices), nrow(bh$edges), length(bh$faces)), c(12L, 18L, 8L))
  bcc <- molecule("Po", 0, 0, 0)
  attr(bcc, "cell") <- list(vectors = rbind(c(-1, 1, 1), c(1, -1, 1), c(1, 1, -1)) * 1.5,
                            cells = c(1L, 1L, 1L))
  bb <- brillouin_zone(bcc)
  expect_identical(c(nrow(bb$vertices), nrow(bb$edges), length(bb$faces)), c(14L, 24L, 12L))
  w <- NGLVieweR_brillouin_zone(si)
  expect_s3_class(w, "NGLVieweR")
  act <- w$x$ouroboros$actions[[1]]
  expect_identical(act$type, "shape")
  expect_equal(length(act$cylinders$radius), 36 + 5)          # edges + path segments
  expect_equal(length(act$spheres$radius), 5)                  # L, G, X, W, K
  expect_true("\u0393" %in% unlist(act$texts$text))
  expect_false(is.null(w$x$ouroboros$view$basis))
})

test_that("plot_dos overlays several densities of states per atom", {
  skip_if_not_installed("ggplot2")
  e <- seq(-5, 5, length.out = 100)
  mk <- function(at, f = NULL, pr = FALSE) {
    d <- data.frame(energy = e, dos = at * exp(-e^2), states = 0)
    if (pr) d$projected <- exp(-(e - 1)^2)
    attr(d, "atoms") <- at
    attr(d, "reference") <- "valence-band maximum"
    if (!is.null(f)) attr(d, "fermi") <- f
    d
  }
  g <- plot_dos(list(a = mk(2), b = mk(16, 0.5, TRUE)), per_atom = TRUE, interactive = FALSE)
  expect_s3_class(g, "ggplot")
  built <- ggplot2::ggplot_build(g)
  # per atom: both curves peak at 1
  lines <- built$data[[which(vapply(g$layers, function(l) inherits(l$geom, "GeomLine"), NA))[1]]]
  expect_equal(max(lines$y), 1, tolerance = 0.01)
  expect_true(any(vapply(g$layers, function(l) inherits(l$geom, "GeomVline"), NA)))
})

test_that("projected DOS: Mulliken weights over all atoms give the total DOS", {
  skip_if_no_pyscf()
  si <- primitive_cell(read_cif(cod_cif_file("9011998"), expand = "cell"))
  cell <- pyscf_cell(si, basis = "gth-szv", pseudo = "gth-pade", verbose = 0L)
  mf <- RPySCF::pyscf_import("pbc.dft")$KRKS(cell, cell$make_kpts(c(2L, 2L, 2L)))
  mf$xc <- "lda,vwn"
  mf$kernel()
  d_all <- density_of_states(mf, sigma = 0.3, project = 1:2, vbm_band = 4)
  expect_equal(d_all$projected, d_all$dos, tolerance = 1e-6)
  d1 <- density_of_states(mf, sigma = 0.3, project = 1, vbm_band = 4)
  expect_equal(d1$projected, d_all$dos / 2, tolerance = 1e-6)      # two equivalent atoms
  expect_identical(attr(d1, "atoms"), 2L)
  expect_null(attr(d1, "fermi"))
  d2 <- density_of_states(mf, kmesh = c(3, 3, 3), sigma = 0.3, project = 1, vbm_band = 4)
  expect_identical(attr(d2, "nk"), 27L)
  expect_equal(approx(d2$energy, d2$states, xout = 0)$y, 8, tolerance = 0.05)
})

test_that("special_kpoints lists the points of the zone with their positions", {
  si <- primitive_cell(read_cif(cod_cif_file("9011998"), expand = "cell"))
  a <- attr(read_cif(cod_cif_file("9011998"), expand = "cell"), "cell")$a
  sp <- special_kpoints(si)
  expect_identical(attr(sp, "lattice"), "fcc")
  expect_identical(sp$point, c("\u0393", "X", "L", "W", "K", "U"))
  expect_false(any(is.na(sp$position)))
  expect_equal(sp$k[sp$point == "X"], 2 * pi / a, tolerance = 1e-10)
  expect_equal(sp$k[sp$point == "L"], sqrt(3) * pi / a, tolerance = 1e-10)
  gr <- suppressMessages(read_cif(cod_cif_file("9011577"), expand = "cell"))
  sg <- special_kpoints(gr)
  ce <- attr(gr, "cell")
  expect_equal(sg$k[sg$point == "K"], 4 * pi / (3 * ce$a), tolerance = 1e-10)
  expect_equal(sg$k[sg$point == "A"], pi / ce$c, tolerance = 1e-10)
  expect_error(special_kpoints(read_cif(cod_cif_file("1516479"))), "not recognised")
})
