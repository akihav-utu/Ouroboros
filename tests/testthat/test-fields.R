# Hydrogen bonds, fragments, molecule superposition, shapes, fields

water_dimer <- function() {
  molecule(c("O", "H", "H", "O", "H", "H"),
           c(-1.551, -1.934, -0.600, 1.351, 1.680, 1.680),
           c(-0.115, 0.763, 0.040, 0.112, -0.355, -0.355),
           c(0, 0, 0, 0, -0.759, 0.759))
}

rotate <- function(m, angle = 0.7, shift = c(1, -2, 3)) {
  R <- matrix(c(cos(angle), sin(angle), 0, -sin(angle), cos(angle), 0, 0, 0, 1), 3)
  xyz <- as.matrix(m[c("x", "y", "z")]) %*% t(R)
  m$x <- xyz[, 1] + shift[1]; m$y <- xyz[, 2] + shift[2]; m$z <- xyz[, 3] + shift[3]
  m
}

test_that("hydrogen_bonds finds the water-dimer bond with its geometry", {
  hb <- hydrogen_bonds(water_dimer())
  expect_identical(nrow(hb), 1L)
  expect_identical(c(hb$donor, hb$hydrogen, hb$acceptor), c(1L, 3L, 4L))
  expect_equal(hb$d_HA, sqrt(sum((c(1.351, 0.112) - c(-0.600, 0.040))^2)), tolerance = 1e-6)
  expect_gt(hb$angle, 170)
  expect_identical(nrow(hydrogen_bonds(water_dimer(), max_distance = 1.5)), 0L)
  expect_identical(nrow(hydrogen_bonds(water_dimer(), between = list(1:3, 4:6))), 1L)
  expect_identical(nrow(hydrogen_bonds(water_dimer(), between = list(1:6))), 0L)
})

test_that("molecule_fragments splits by connectivity", {
  fr <- molecule_fragments(water_dimer())
  expect_identical(fr, list(1:3, 4:6))
  expect_identical(.hill_formula(.sub_molecule(water_dimer(), fr[[2]])$symbol), "H2O")
})

test_that("addHydrogenBonds draws alternating dashes with distance labels", {
  w <- NGLVieweR_mole(water_dimer()) |> addHydrogenBonds(water_dimer())
  a <- w$x$ouroboros$actions[[1]]
  expect_identical(a$type, "shape")
  n <- length(a$cylinders$radius)
  expect_gt(n, 3)
  expect_identical(length(a$cylinders$p1), 3L * n)
  expect_identical(unclass(a$texts$text), formatC(attr(w, "hydrogen_bonds")$d_HA, format = "f",
                                                   digits = 2))
  # first cylinder: the full white line, then black dashes on it
  expect_equal(unclass(a$cylinders$color)[1:6], c(1, 1, 1, 0, 0, 0))
})

test_that("align_molecule superposes, names atoms and copies bond orders", {
  ref <- molecule(c("C", "C", "C", "O"), c(0, 1.25, 2.5, 3.75), c(0, 0.85, 0, 0.85), 0,
                  label = c("C1", "C2", "C3", "O1"),
                  bonds = data.frame(from = 1:3, to = 2:4, order = c(1L, 1L, 2L)))
  x <- rotate(molecule(c("C", "C", "O"), c(1.25, 2.5, 3.75), c(0.85, 0, 0.85), 0))
  al <- align_molecule(x, ref)
  expect_lt(attr(al, "alignment")$rmsd, 1e-6)
  expect_identical(al$label, c("C2", "C3", "O1"))
  expect_equal(al$x, ref$x[2:4], tolerance = 1e-6)
  b <- attr(al, "bonds")
  expect_identical(b$order[b$from == 2 & b$to == 3 | b$from == 3 & b$to == 2], 2L)
  expect_error(align_molecule(ref, x), "no match")
  # hydrogens: nearest reference H on the matched atom; H in place of a missing one
  w <- water_dimer()[1:3, ]
  wr <- molecule(w$symbol, w$x, w$y, w$z, label = c("O", "H1", "H2"))
  wa <- align_molecule(rotate(molecule(w$symbol, w$x, w$y, w$z)[c(1, 3, 2), ]), wr)
  expect_identical(wa$label, c("O", "H2", "H1"))
})

test_that("transform_structure applies and inverts a rigid motion", {
  s <- read_structure(test_path("fixtures", "1stp.pdb"))
  R <- matrix(c(0, 1, 0, -1, 0, 0, 0, 0, 1), 3)
  t1 <- transform_structure(s, R, c(1, 2, 3))
  back <- transform_structure(t1, R, c(1, 2, 3), inverse = TRUE)
  a0 <- structure_atoms(s); a2 <- structure_atoms(back)
  expect_equal(a2$x, a0$x, tolerance = 2e-3)
  expect_equal(structure_atoms(t1)$x, -a0$y + 1, tolerance = 2e-3)
})

test_that("plane_points lie on the molecular plane", {
  m <- rotate(molecule(rep("C", 6), 1.39 * cos((0:5) * pi / 3), 1.39 * sin((0:5) * pi / 3), 0))
  p <- plane_points(m, spacing = 0.5, margin = 1)
  pl <- attr(p, "plane")
  d <- as.matrix(sweep(p[c("x", "y", "z")], 2, pl$centre)) %*% pl$normal
  expect_lt(max(abs(d)), 1e-9)
  expect_equal(min(p$d_atom), 0, tolerance = 0.3)
})

test_that("electric_field differentiates a cube (exact for a linear potential)", {
  cube <- read_cube(toy_cube_text())
  idx <- arrayInd(seq_along(cube$data), dim(cube$data))
  pos <- sweep((idx - 1) %*% cube$axes, 2, cube$origin, "+")
  cube$data[] <- 0.3 * pos[, 1] - 0.2 * pos[, 2] + 0.1 * pos[, 3]
  ctr <- (cube$origin + (dim(cube$data) - 1) / 2 * diag(cube$axes)) * .BOHR
  f <- electric_field(cube, data.frame(x = ctr[1], y = ctr[2], z = ctr[3]))
  expect_equal(c(f$Ex, f$Ey, f$Ez), c(-0.3, 0.2, -0.1), tolerance = 1e-10)
  far <- electric_field(cube, data.frame(x = 1e3, y = 0, z = 0))
  expect_true(is.na(far$E))
  w <- addFieldArrows(NGLVieweR_mole(water()), rbind(f, f))
  expect_identical(length(w$x$ouroboros$actions[[1]]$cones$radius), 2L)
})

test_that("the hook draws shapes, also as gallery components with MEP surfaces", {
  w <- NGLVieweR_mole(water_dimer()) |> addHydrogenBonds(water_dimer())
  r <- run_hook(w)
  expect_length(r$shapes, 1)
  expect_identical(r$shapes[[1]]$name, "hydrogen bonds")
  expect_gt(r$shapes[[1]]$cylinder, 3)
  expect_length(r$shapes[[1]]$text, 1)
  expect_true(any(vapply(r$reps, function(p) identical(p$type, "buffer"), TRUE)))
  cube <- read_cube(toy_cube_text())
  items <- list(.gallery_item("one", focus = "mol", components = list(
    .gallery_molecule(water(), name = "mol"),
    .shape(spheres = data.frame(x = 0, y = 0, z = 0), name = "dot"),
    .gallery_mep(cube, cube, isolevel = 1e4, domain = c(-1, 1)))))
  g <- .gallery(NGLVieweR_mole(water()), items)
  r2 <- run_hook(g[[1]])
  expect_length(r2$errors, 0)
  expect_identical(r2$shapes[[1]]$sphere, 1L)
  surf <- Filter(function(p) identical(p$param$colorScheme, "volume"), r2$reps)
  expect_gte(length(surf), 1)   # drawn for the picture and again when shown
  expect_true(any(vapply(r2$focus, function(f) identical(f$comp, "mol"), TRUE)))
})

test_that("density_difference, mep_points and electric_field agree with PySCF", {
  skip_if_no_pyscf()
  dimer <- water_dimer()
  scf <- function(m, cart = FALSE) {
    mol <- RPySCF::gto_M(atom = as_atom(m), basis = "sto-3g", cart = cart, verbose = 0L)
    mf <- RPySCF::pyscf_import("scf")$RHF(mol)
    mf$conv_tol <- 1e-10
    mf$kernel()
    mf
  }
  mf <- scf(dimer)
  ghost <- function(k) { m <- dimer; m$ghost <- !seq_len(6) %in% list(1:3, 4:6)[[k]]; m }
  cp <- list(scf(ghost(1)), scf(ghost(2)))
  own <- list(scf(.sub_molecule(dimer, 1:3)), scf(.sub_molecule(dimer, 4:6)))
  for (parts in list(cp, own)) {
    d <- density_difference(mf, parts, nx = 40, ny = 40, nz = 40, margin = 4)
    expect_lt(abs(sum(d$data) * abs(det(d$axes))), 0.01)   # charge is conserved
    expect_gt(max(d$data), 0.005)
  }
  expect_error(density_difference(mf, list(scf(rotate(dimer[1:3, ])))), "not an atom")
  # potential at points equals the cube; field from points equals field from cube
  cube <- mep_cube(mf, nx = 30, ny = 30, nz = 30, margin = 3)
  i <- cbind(c(3, 15, 27), c(5, 15, 20), c(10, 15, 25))
  P <- sweep((i - 1) %*% cube$axes, 2, cube$origin, "+") * .BOHR
  # the cube header rounds the grid steps to 1e-6 Bohr
  expect_equal(mep_points(mf, P), cube$data[i], tolerance = 1e-4)
  pts <- data.frame(x = c(0, 2.5), y = c(1.8, -1.5), z = c(1.5, 0.8))
  fine <- mep_cube(mf, resolution = 0.1, margin = 4)
  expect_equal(unlist(electric_field(mf, pts)[c("Ex", "Ey", "Ez")]),
               unlist(electric_field(fine, pts)[c("Ex", "Ey", "Ez")]), tolerance = 0.02)
  # Cartesian basis: cubegen.mep works through the point-charge workaround
  mfc <- scf(dimer[1:3, ], cart = TRUE)
  expect_s3_class(mep_cube(mfc, nx = 10, ny = 10, nz = 10), "ouroboros_cube")
})

toy_plane <- function() {
  # potential of a unit point charge at the origin (1/r, r in Angstrom),
  # masked within 0.5 Angstrom
  u <- seq(-4, 4, by = 0.1); v <- seq(-3, 3, by = 0.1)
  r <- sqrt(outer(u^2, v^2, "+"))
  val <- 1 / r
  val[r < 0.5] <- NA
  structure(list(u = u, v = v, value = val, centre = c(0, 0, 1), e1 = c(1, 0, 0),
                 e2 = c(0, 1, 0), normal = c(0, 0, 1)), class = "ouroboros_plane")
}

test_that("contours of a plane map lie on the level sets, in the plane", {
  s <- .contour_shape(toy_plane(), levels = c(0.5, 1), labels = c("half", "one"))
  P <- matrix(s$cylinders$p1, ncol = 3, byrow = TRUE)
  r <- sqrt(rowSums(P[, 1:2]^2))
  expect_true(all(abs(r - 1) < 0.02 | abs(r - 2) < 0.02))
  expect_true(all(abs(P[, 3] - 1) < 1e-9))
  expect_setequal(unclass(s$texts$text), c("half", "one"))
  w <- addContours(NGLVieweR_mole(water()), toy_plane(), levels = c(0.5, 1))
  expect_identical(w$x$ouroboros$actions[[1]]$type, "shape")
})

test_that("field lines of a point charge run outwards and keep their distance", {
  fl <- field_lines(toy_plane(), separation = 0.6)
  expect_gt(length(fl), 5)
  for (l in fl) {
    r <- sqrt(l$u^2 + l$v^2)
    expect_gt(r[nrow(l)], r[1])                 # along E = -grad(1/r): outwards
    expect_true(all(abs(l$z - 1) < 1e-9))
  }
  s <- .field_line_shape(fl, head_radius = 0.1)
  expect_gte(length(s$cones$radius), length(fl))
  expect_equal(unique(unclass(s$cones$radius)), 0.1)
})

test_that("field arrows have heads of their own size", {
  f <- data.frame(x = 0, y = 0, z = 0, Ex = 0.01, Ey = 0, Ez = 0, E = 0.01)
  w <- addFieldArrows(NGLVieweR_mole(water()), f, head_radius = 0.12, head_length = 0.3)
  a <- w$x$ouroboros$actions[[1]]
  expect_equal(unclass(a$cones$radius), 0.12)
  expect_equal(a$cones$p2[1] - a$cones$p1[1], 0.3, tolerance = 1e-3)
})

test_that("a visibility toggle adds a button that hides its structure", {
  w <- NGLVieweR_mole(water()) |> addVisibilityToggle("water", structure = 1)
  expect_error(addVisibilityToggle(w, "x"), "structure")
  r <- run_hook(w, "toggle")
  expect_identical(unlist(r$buttons), "Hide water")
  expect_identical(unlist(r$buttonsAfter), "Show water")
  expect_true(any(vapply(r$hidden, function(h) identical(h$comp, "structure 1") &&
                           identical(h$visible, FALSE), TRUE)))
})

test_that("a colour-scale toggle switches MEP surfaces between scales", {
  cube <- read_cube(toy_cube_text())
  w <- NGLVieweR_mole(water()) |>
    addVisibilityToggle("water", structure = 1) |>
    addColorScaleToggle()
  a <- w$x$ouroboros$actions[[length(w$x$ouroboros$actions)]]
  expect_identical(a$type, "colorscale")
  expect_identical(names(a$scales), c("rwb", "gaussview"))
  expect_identical(unclass(a$scales$gaussview), color_scale("gaussview"))
  expect_error(addColorScaleToggle(w, scales = "rwb"), "two named")
  # the button sits in the bar after the visibility toggle; a click recolours
  # the surface coloured by a volume and leaves other representations alone
  g <- .gallery(w, list(.gallery_item("mep", components = list(
    .gallery_mep(cube, cube, isolevel = 1e4, domain = c(-1, 1))))))
  r <- run_hook(g[[1]], "scale")
  expect_length(r$errors, 0)
  expect_identical(unlist(r$buttons), c("Hide water", "Colours: rwb"))
  expect_identical(unlist(r$buttonsAfter), c("Hide water", "Colours: gaussview"))
  expect_gte(length(r$reprParams), 1)
  expect_true(all(vapply(r$reprParams, function(q) identical(unlist(q$param$colorScale),
                                                             color_scale("gaussview")), NA)))
  expect_identical(unlist(r$buttonsShown), c("Hide water", "Colours: rwb"))
  # without a surface coloured by a potential the colour button is hidden
  r0 <- run_hook(w)
  expect_identical(unlist(r0$buttons), c("Hide water", "Colours: rwb"))
  expect_identical(unlist(r0$buttonsShown), "Hide water")
})

test_that("mep_colors takes the domain and contrast from the surface", {
  # spherical density exp(-r), potential z / r: on the surface |V| = |cos theta|,
  # uniform in [0, 1] over the area, so the 95 % quantile is 0.95 and the
  # median 0.5
  g <- seq(-6, 6, by = 0.2)
  X <- as.matrix(expand.grid(g, g, g)); rr <- sqrt(rowSums(X^2))
  mk <- function(v) structure(list(origin = rep(-6, 3), axes = diag(0.2, 3), n = rep(length(g), 3),
                                   data = array(v, rep(length(g), 3))), class = "ouroboros_cube")
  rho <- mk(exp(-rr)); pot <- mk(ifelse(rr > 0, X[, 3] / rr, 0))
  mc <- mep_colors(rho, pot, isolevel = exp(-3))
  expect_equal(mc$domain[2], 0.95, tolerance = 0.05)
  expect_equal(mc$domain[1], -mc$domain[2])
  expect_equal(mc$median, 0.5, tolerance = 0.06)
  expect_equal(mc$gamma, 1)            # median already halfway out
  expect_named(mc$scales, c("rwb", "gaussview"))
  expect_length(mc$scales$rwb, 33)
  expect_identical(toupper(mc$scales$rwb[c(1, 17, 33)]), toupper(c("#FF0000", "#FFFFFF", "#0000FF")))
  # a potential concentrated near 0 gets gamma < 1, and more colour at the median
  pot2 <- mk(ifelse(rr > 0, (X[, 3] / rr)^3, 0))
  mc2 <- mep_colors(rho, pot2, isolevel = exp(-3))
  expect_lt(mc2$gamma, 1)
  expect_equal((mc2$median / mc2$domain[2])^mc2$gamma, 0.5, tolerance = 1e-6)
  expect_equal(mep_colors(rho, pot2, isolevel = exp(-3), contrast = FALSE)$gamma, 1)
  expect_error(mep_colors(rho, mk(1)[c("origin")], isolevel = 0.1))
})

test_that("a gallery picture keeps its own view, not the widget's", {
  b <- c(0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1)
  w <- NGLVieweR_mole(water_dimer())
  g <- .gallery(w, list(.gallery_item("one", basis = b, focus = "mol",
                                      components = list(.gallery_molecule(water(), name = "mol")))))
  w1 <- g[[1]]
  if (is.function(w1$preRenderHook)) w1 <- w1$preRenderHook(w1)
  expect_false(is.null(w1$x$ouroboros$view$basis))   # the widget has a view of its own
  r <- run_hook(w1)
  expect_length(r$errors, 0)
  expect_equal(unlist(r$align[[length(r$align)]]), b)
})

test_that("the reset key returns a gallery picture to its own zoom", {
  b <- c(0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1)
  w <- NGLVieweR_mole(water_dimer())
  g <- .gallery(w, list(.gallery_item("one", basis = b, focus = "mol",
                                      components = list(.gallery_molecule(water(), name = "mol")))))
  w1 <- g[[1]]
  if (is.function(w1$preRenderHook)) w1 <- w1$preRenderHook(w1)
  r <- run_hook(w1, "reset")
  expect_length(r$errors, 0)
  expect_equal(unlist(r$align[[1]]), b)
  expect_true(any(vapply(r$focus, function(f) identical(f$comp, "mol"), NA)))
})

test_that("representations that do not write depth are drawn last", {
  items <- list(.gallery_item("one", components = list(
    .gallery_molecule(water(), name = "frame",
                      reps = list(list(type = "licorice", param = list(depthWrite = FALSE)))),
    .gallery_molecule(water(), name = "mol"))))
  r <- run_hook(.gallery(NGLVieweR_mole(water()), items)[[1]])
  ord <- stats::setNames(lapply(r$renderOrders, function(x) unlist(x$orders)),
                         vapply(r$renderOrders, function(x) x$comp, ""))
  expect_identical(ord$frame, 4L)
  expect_identical(ord$mol, 2L)
})

test_that("mep_plane masks the atom cores of the molecule", {
  skip_if_no_pyscf()
  dimer <- water_dimer()
  m <- dimer; m$ghost <- seq_len(6) > 3
  mol <- RPySCF::gto_M(atom = as_atom(m), basis = "sto-3g", verbose = 0L)
  mf <- RPySCF::pyscf_import("scf")$RHF(mol)
  mf$kernel()
  mp <- mep_plane(mf, dimer, spacing = 0.3, margin = 2)
  expect_s3_class(mp, "ouroboros_plane")
  expect_false(anyNA(mp$value))            # nothing is masked by default
  cell <- function(q) c(which.min(abs(mp$u - sum((q - mp$centre) * mp$e1))),
                        which.min(abs(mp$v - sum((q - mp$centre) * mp$e2))))
  masked <- mep_plane(mf, dimer, spacing = 0.3, margin = 2, mask = 1:3)
  expect_true(is.na(masked$value[matrix(cell(unlist(dimer[1, c("x", "y", "z")])), 1)]))
  expect_false(is.na(masked$value[matrix(cell(unlist(dimer[4, c("x", "y", "z")])), 1)]))
  # a box of half-widths 4 x 3 Angstrom about the centre of the atoms
  box <- mep_plane(mf, dimer, spacing = 0.3, extent = c(4, 3))
  expect_equal(range(box$u), c(-4, 4), tolerance = 0.3)
  expect_equal(range(box$v), c(-3, 3), tolerance = 0.3)
  # without stop points the lines run into the nuclei; with them they end there
  fl <- field_lines(mp, stop_points = dimer, stop_radius = 0.4)
  expect_gt(length(fl), 0)
  d <- vapply(fl, function(l) min(sqrt(colSums((t(as.matrix(dimer[c("x", "y", "z")])) -
                                                  unlist(l[nrow(l), c("x", "y", "z")]))^2))),
              numeric(1))
  expect_true(all(d > 0.1))
})
