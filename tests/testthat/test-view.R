# Default view of NGLVieweR_mole(): object-aware orientation (three-quarter
# tilt by default, face-on and edge-on as options) and a zoom that fills a
# given fraction of the viewer with the atoms and the visible isosurfaces.

# Camera distance of the hook's exact zoom fit, from fit$points (x, y, z, r
# per point, screen axes relative to the centre): the smallest distance at
# which every sphere's outline (tangent planes through the camera) lies
# within the fill fraction of a viewer with the given aspect and 40 degree
# vertical field of view
fit_distance <- function(points, fill, aspect = 800 / 450, fov = 40) {
  P <- matrix(points, 4)
  f <- fill * tan(fov / 2 * pi / 180)
  slope <- function(c, d, r) (abs(c) * d + r * sqrt(pmax(c^2 + d^2 - r^2, 0))) / (d^2 - r^2)
  ok <- function(D) {
    d <- D - P[3, ]
    all(d > P[4, ]) && all(slope(P[1, ], d, P[4, ]) <= f * aspect) &&
      all(slope(P[2, ], d, P[4, ]) <= f)
  }
  stats::uniroot(function(D) if (ok(D)) 1 else -1, c(max(P[3, ] + P[4, ]) + 1e-9, 1e4),
                 tol = 1e-10)$root
}

# Fraction of the viewer width and height that the outlines fill at camera
# distance D
fit_fill <- function(points, D, aspect = 800 / 450, fov = 40) {
  P <- matrix(points, 4)
  t <- tan(fov / 2 * pi / 180)
  slope <- function(c, d, r) (abs(c) * d + r * sqrt(pmax(c^2 + d^2 - r^2, 0))) / (d^2 - r^2)
  d <- D - P[3, ]
  c(x = max(slope(P[1, ], d, P[4, ])) / (t * aspect), y = max(slope(P[2, ], d, P[4, ])) / t)
}

water_planar <- function() {
  # water in the yz plane, normal along x
  molecule(c("O", "H", "H"), x = c(0, 0, 0), y = c(0, 0.7572, -0.7572),
           z = c(0.1173, -0.4692, -0.4692), title = "water")
}

# A synthetic cube around water with two lobes along the plane normal (x),
# like the water 1b1 orbital: +0.2 at x = +1.2 Angstrom, -0.2 at x = -1.2.
lobe_cube <- function(r_lobe = 0.6, centre = 1.2, extent = 4, n = 33) {
  b <- 1 / 0.52917721                                     # Bohr per Angstrom
  g <- seq(-extent, extent, length.out = n)
  step <- diff(g[1:2]) * b
  d <- array(0, c(n, n, n))
  for (i in seq_len(n)) for (j in seq_len(n)) for (k in seq_len(n)) {
    p <- c(g[i], g[j], g[k])
    if (sum((p - c(centre, 0, 0))^2) < r_lobe^2) d[i, j, k] <- 0.2
    if (sum((p + c(centre, 0, 0))^2) < r_lobe^2) d[i, j, k] <- -0.2
  }
  structure(list(comment = c("lobes", "test"), origin = rep(-extent * b, 3),
                 axes = diag(step, 3), n = c(n, n, n), data = d, values = NULL,
                 molecule = water_planar()), class = "ouroboros_cube")
}

view_axis <- function(w) {                     # the direction towards the viewer
  b <- matrix(w$x$ouroboros$view$basis, 4)[1:3, 1:3]
  b[, 3]
}
angle_deg <- function(u, v) acos(min(1, abs(sum(u * v)) / sqrt(sum(u^2) * sum(v^2)))) * 180 / pi
normal <- c(1, 0, 0)

test_that("the default view is a three-quarter view tilted 25 degrees from face-on", {
  w <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar()))
  expect_equal(angle_deg(view_axis(w), normal), 25, tolerance = 1e-6)
  wf <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar(), view = "face"))
  expect_equal(angle_deg(view_axis(wf), normal), 0, tolerance = 1e-6)
  we <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar(), view = "edge"))
  expect_equal(angle_deg(view_axis(we), normal), 90, tolerance = 1e-6)
  wt <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar(), tilt = 40))
  expect_equal(angle_deg(view_axis(wt), normal), 40, tolerance = 1e-6)
})

test_that("the default view and fill can be set with options", {
  old <- options(Ouroboros.view = "face", Ouroboros.fill = 0.7)
  on.exit(options(old))
  w <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar()))
  expect_equal(angle_deg(view_axis(w), normal), 0, tolerance = 1e-6)
  expect_equal(w$x$ouroboros$view$fit$fill, 0.7)
})

test_that("rotate is applied after the preset, orient = FALSE keeps the identity", {
  w0 <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar()))
  w1 <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar(), rotate = c(0, 30, 0)))
  b0 <- matrix(w0$x$ouroboros$view$basis, 4)
  expect_equal(matrix(w1$x$ouroboros$view$basis, 4),
               matrix(Ouroboros:::.rotate_basis(c(b0), c(0, 30, 0)), 4), tolerance = 1e-10)
  wi <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar(), orient = FALSE))
  expect_null(wi$x$ouroboros$view$basis)
  expect_false(is.null(wi$x$ouroboros$view$fit))     # the zoom is still fitted
})

test_that("an isosurface takes part in the orientation: out-of-plane lobes are not hidden", {
  w <- NGLVieweR_mole(water_planar()) |> addCube(lobe_cube(), isolevel = 0.1, name = "lobes")
  w <- Ouroboros:::.finalise_view(w)
  # face-on (the old view) would look straight along the lobe axis
  expect_gt(angle_deg(view_axis(w), normal), 45)
})

test_that("the zoom fits the atoms and the visible surfaces, with fill 0.9 by default", {
  w <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar(), view = "face"))
  f <- w$x$ouroboros$view$fit
  expect_equal(f$fill, 0.9)
  pad <- 0.3                                   # ball+stick: 0.15 x aspect ratio 2
  # face-on: the screen plane is the molecular plane; half extents are the
  # atoms' half spans plus the drawn atom radius
  half <- sort(f$half[1:2])
  spans <- sort(c(0.7572, (0.1173 + 0.4692) / 2))
  expect_equal(half, spans + pad, tolerance = 1e-6)
  expect_equal(f$half[3], pad, tolerance = 1e-6)        # flat molecule: depth = padding
  expect_equal(f$center, c(0, 0, (0.1173 - 0.4692) / 2), tolerance = 1e-6)
  # with the lobes the fitted region grows to include them (1.2 + 0.6 Angstrom from the plane)
  wl <- NGLVieweR_mole(water_planar(), view = "face") |>
    addCube(lobe_cube(), isolevel = 0.1, name = "lobes")
  fl <- Ouroboros:::.finalise_view(wl)$x$ouroboros$view$fit
  # face-on looks at the molecule along the lobe axis: the lobes give depth
  expect_gt(fl$half[3], 1.6)
  # in the default view the lobe axis lies in the screen plane
  wd <- NGLVieweR_mole(water_planar()) |> addCube(lobe_cube(), isolevel = 0.1, name = "lobes")
  fd <- Ouroboros:::.finalise_view(wd)$x$ouroboros$view$fit
  expect_gt(max(fd$half[1:2]), 1.6)
})

test_that("volumes hidden at the start by a toggle do not drive the view", {
  w <- NGLVieweR_mole(water_planar()) |>
    addCube(lobe_cube(), isolevel = 0.1, name = "lobes") |>
    addVisibilityToggle("lobes", names = "lobes", visible = FALSE)
  w0 <- NGLVieweR_mole(water_planar())
  expect_equal(Ouroboros:::.finalise_view(w)$x$ouroboros$view$fit,
               Ouroboros:::.finalise_view(w0)$x$ouroboros$view$fit, tolerance = 1e-10)
})

test_that("the raw surface points are not sent to the browser", {
  w <- NGLVieweR_mole(water_planar()) |> addCube(lobe_cube(), isolevel = 0.1, name = "lobes")
  expect_true(is.function(w$preRenderHook))
  x <- Ouroboros:::.finalise_view(w)$x
  expect_null(x$ouroboros$view$objects)
  # only the fit points (at most 600, the ones that can be outermost) go
  expect_lte(length(x$ouroboros$view$fit$points), 600 * 4)
  expect_lt(nchar(htmlwidgets:::toJSON(x$ouroboros$view)), 25000)
})

test_that("the hook sets the camera distance from the fit (fill, aspect, field of view)", {
  w <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar()))
  res <- run_hook(w)
  f <- w$x$ouroboros$view$fit
  zm <- res$zoomMove[[length(res$zoomMove)]]
  d <- fit_distance(f$points, f$fill)
  expect_equal(zm$zoom, -d, tolerance = 1e-6)
  expect_equal(unlist(zm$center), f$center, tolerance = 1e-6)
  # the outermost outline fills exactly the fill fraction
  expect_equal(max(fit_fill(f$points, d)), f$fill, tolerance = 1e-6)
})

test_that("a diatomic along the screen fills 0.9 of the width, sphere outlines included", {
  h2 <- molecule(c("H", "H"), c(-0.37085, 0.37085), c(0, 0), c(0, 0))
  w <- Ouroboros:::.finalise_view(NGLVieweR_mole(h2))
  res <- run_hook(w)
  f <- w$x$ouroboros$view$fit
  D <- -res$zoomMove[[length(res$zoomMove)]]$zoom
  fill <- fit_fill(f$points, D)
  expect_equal(unname(fill["x"]), 0.9, tolerance = 1e-6)
  expect_lt(fill["y"], 0.9)
  # (|x| + r) / d, which ignores that a near sphere looks wider, would overfill
  P <- matrix(f$points, 4); t <- tan(20 * pi / 180)
  D_old <- max((abs(P[1, ]) + P[4, ]) / (0.9 * t * 800 / 450) + P[3, ])
  expect_gt(fit_fill(f$points, D_old)["x"], 0.95)
})

test_that("fit points are relative to the centre, with the drawn atom radius", {
  w <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar(), view = "face"))
  f <- w$x$ouroboros$view$fit
  P <- matrix(f$points, 4)
  expect_equal(ncol(P), 3)
  expect_equal(P[4, ], rep(0.3, 3))
  # the outermost atom + radius is the half extent
  expect_equal(max(abs(P[1, ]) + P[4, ]), f$half[1], tolerance = 1e-4)
  ws <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar(), representation = "spacefill"))
  expect_equal(matrix(ws$x$ouroboros$view$fit$points, 4)[4, 1], 1.8)
  # large sets are thinned
  expect_length(Ouroboros:::.fit_points(matrix(rnorm(3000), ncol = 3), rep(0, 1000)), 600 * 4)
})

# A flat ring (benzene-like carbon hexagon) with pi lobes above and below it
pi_ring <- function() {
  a <- (0:5) * pi / 3
  m <- molecule(rep("C", 6), x = 1.39 * cos(a), y = 1.39 * sin(a), z = rep(0, 6))
  b <- 1 / 0.52917721
  g <- seq(-4, 4, length.out = 33); n <- length(g); step <- diff(g[1:2]) * b
  d <- array(0, c(n, n, n))
  for (i in seq_len(n)) for (j in seq_len(n)) for (k in seq_len(n)) {
    r <- sqrt(g[i]^2 + g[j]^2)
    if (abs(r - 1.39) < 0.5 && abs(abs(g[k]) - 0.9) < 0.5) d[i, j, k] <- sign(g[k]) * 0.2
  }
  cube <- structure(list(comment = c("pi", "test"), origin = rep(-4 * b, 3),
                         axes = diag(step, 3), n = c(n, n, n), data = d, values = NULL,
                         molecule = m), class = "ouroboros_cube")
  list(m = m, cube = cube)
}

test_that("the three-quarter tilt is 45 degrees for surfaces on both sides of a flat molecule", {
  p <- pi_ring()
  w <- NGLVieweR_mole(p$m) |> addCube(p$cube, isolevel = 0.1, name = "pi")
  w <- Ouroboros:::.finalise_view(w)
  expect_equal(angle_deg(view_axis(w), c(0, 0, 1)), 45, tolerance = 1e-6)
  # the flat molecule alone, and water with its lobes in the screen plane: 25
  w0 <- Ouroboros:::.finalise_view(NGLVieweR_mole(p$m))
  expect_equal(angle_deg(view_axis(w0), c(0, 0, 1)), 25, tolerance = 1e-6)
  wl <- NGLVieweR_mole(water_planar()) |> addCube(lobe_cube(), isolevel = 0.1, name = "lobes")
  wl <- Ouroboros:::.finalise_view(wl)
  expect_equal(wl$x$ouroboros$view$tilt_used, 25)
  # an explicit tilt wins
  wt <- Ouroboros:::.finalise_view(NGLVieweR_mole(p$m, tilt = 30) |>
                                     addCube(p$cube, isolevel = 0.1, name = "pi"))
  expect_equal(angle_deg(view_axis(wt), c(0, 0, 1)), 30, tolerance = 1e-6)
})

test_that("shapes enlarge the zoom fit but do not change the orientation", {
  w0 <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar()))
  arrow <- data.frame(x1 = 0, y1 = 0, z1 = 0, x2 = 0, y2 = 0, z2 = 5)
  w1 <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar()) |> addShape(arrows = arrow, name = "arrow"))
  expect_equal(w1$x$ouroboros$view$basis, w0$x$ouroboros$view$basis)
  expect_gt(max(w1$x$ouroboros$view$fit$half), max(w0$x$ouroboros$view$fit$half) + 1)
  # a shape hidden at the start is left out
  w2 <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar()) |>
    addShape(arrows = arrow, name = "arrow") |> addVisibilityToggle("arrow", names = "arrow", visible = FALSE))
  expect_equal(w2$x$ouroboros$view$fit, w0$x$ouroboros$view$fit, tolerance = 1e-10)
})

test_that("a focus action keeps its own zoom", {
  w <- NGLVieweR_mole(water_planar())
  w <- Ouroboros:::.add_action(w, list(type = "focus", sele = "1"))
  v <- Ouroboros:::.finalise_view(w)$x$ouroboros$view
  expect_null(v$fit)
  expect_false(is.null(v$basis))
})

test_that("NGLVieweR_structure() gets the same view and fit", {
  st <- read_structure(write_pdb(water_planar()), format = "pdb")
  w <- Ouroboros:::.finalise_view(NGLVieweR_structure(st, representation = "ball+stick"))
  v <- w$x$ouroboros$view
  expect_false(is.null(v$basis))
  expect_equal(v$fit$fill, 0.9)
  expect_equal(angle_deg(view_axis(w), normal), 25, tolerance = 1e-6)
  wf <- Ouroboros:::.finalise_view(NGLVieweR_structure(st, view = "face"))
  expect_equal(angle_deg(view_axis(wf), normal), 0, tolerance = 1e-6)
})

test_that("gallery items get their own object-aware basis and fit", {
  p <- pi_ring()
  w <- NGLVieweR_mole(p$m)
  items <- list(Ouroboros:::.gallery_item("pi", list(Ouroboros:::.gallery_volume(p$cube, isolevel = 0.1, name = "pi"))),
                Ouroboros:::.gallery_item("plain", list()))
  g <- Ouroboros:::.gallery(w, items)
  wg <- g[[1]]
  it <- wg$x$ouroboros$actions[[length(wg$x$ouroboros$actions)]]$items
  b1 <- matrix(it[[1]]$basis, 4)[1:3, 3]
  b2 <- matrix(it[[2]]$basis, 4)[1:3, 3]
  expect_equal(angle_deg(b1, c(0, 0, 1)), 45, tolerance = 1e-6)    # pi lobes: auto tilt 45
  expect_equal(angle_deg(b2, c(0, 0, 1)), 25, tolerance = 1e-6)
  expect_false(is.null(it[[1]]$fit))
  expect_null(it[[1]]$components[[1]]$view_points)                 # not sent to the browser
  expect_gt(it[[1]]$fit$half[3], it[[2]]$fit$half[3])
})

test_that("the hook fits gallery items with their fit", {
  p <- pi_ring()
  w <- NGLVieweR_mole(p$m)
  g <- Ouroboros:::.gallery(w, list(Ouroboros:::.gallery_item("pi",
         list(Ouroboros:::.gallery_volume(p$cube, isolevel = 0.1, name = "pi")))))
  res <- run_hook(g[[1]])
  expect_gte(length(res$zoomMove), 2)                               # the base view and the item
})

test_that("a lopsided surface keeps its direction in the screen plane", {
  # a wide, flat lobe displaced along +z from one atom (like a single sp
  # hybrid): its axis is the shortest principal axis, which the plain
  # three-quarter rule would look along
  th <- seq(0, 2 * pi, length.out = 41)[-1]
  lobe <- do.call(rbind, lapply(c(0.5, 1.5, 2.5, 3), function(r)
    do.call(rbind, lapply(c(0.8, 1.6), function(z) cbind(r * cos(th), r * sin(th), z)))))
  v <- .view_compute(matrix(0, 1, 3), list(lobe))
  B <- matrix(v$basis, 4)[1:3, 1:3]
  s <- as.vector(t(B) %*% c(0, 0, 1))                 # +z in screen coordinates
  expect_gt(s[1], 0.99)                              # along screen x, to the right
  expect_lt(abs(s[3]), 0.01)                         # not into the screen
  # a centred surface keeps the principal-axes view
  ring <- lobe; ring[, 3] <- ring[, 3] - mean(ring[, 3])
  v0 <- .view_compute(matrix(0, 1, 3), list(ring))
  b0 <- .rotate_basis(.basis_from_points(list(matrix(0, 1, 3), ring)), c(v0$tilt_used, 0, 0))
  expect_equal(v0$basis, b0)
  # a lone pair beside a flat molecule: along screen x, the molecule still
  # face-on before the tilt (its normal is the viewing axis, tilted about x)
  mol <- cbind(c(-2, 2, 0, 0), c(0, 0, -1, 1), 0)
  lp <- cbind(3 + 0.3 * cos(th), 0.3 * sin(th), 0)
  v1 <- .view_compute(mol, list(lp))
  B1 <- matrix(v1$basis, 4)[1:3, 1:3]
  expect_gt(as.vector(t(B1) %*% c(1, 0, 0))[1], 0.99)
  expect_lt(abs(as.vector(t(B1) %*% c(0, 0, 1))[1]), 0.01)
  # whatever the tilt, the lopsided direction stays in the screen plane
  for (tl in c(0, 25, 45, 80)) {
    vt <- .view_compute(matrix(0, 1, 3), list(lobe), tilt = tl)
    expect_lt(abs(as.vector(t(matrix(vt$basis, 4)[1:3, 1:3]) %*% c(0, 0, 1))[3]), 1e-8)
  }
})

test_that("a gallery item with its own basis keeps it and gets the zoom fit", {
  cb <- read_cube(toy_cube_text())
  b <- .rotate_basis(c(1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1), c(30, 20, 0))
  items <- list(Ouroboros:::.gallery_item(
    "fixed", basis = b,
    components = list(suppressWarnings(Ouroboros:::.gallery_volume(cb, isolevel = 1000)))))
  a <- Ouroboros:::.gallery(NGLVieweR_mole(water()), items)[[1]]$x$ouroboros$actions[[1]]
  expect_equal(as.numeric(a$items[[1]]$basis), b)                  # basis as given
  expect_false(is.null(a$items[[1]]$fit))                          # but fitted
  v <- .view_compute(matrix(0, 1, 3), list(matrix(c(1, 0, 0, -1, 0, 0), 2, byrow = TRUE)),
                     basis = b)
  expect_equal(v$basis, b)
  expect_null(v$tilt_used)
  # with focus (e.g. the base pairs) no fit, as before
  items[[1]]$focus <- "volume"
  a2 <- Ouroboros:::.gallery(NGLVieweR_mole(water()), items)[[1]]$x$ouroboros$actions[[1]]
  expect_null(a2$items[[1]]$fit)
})

# chair cyclohexane (D3d): the C3 axis along z
chair <- function() {
  a <- (0:5) * pi / 3
  molecule(rep("C", 6), x = 1.45 * cos(a), y = 1.45 * sin(a), z = rep(c(0.25, -0.25), 3))
}

test_that("the spread view puts the main axis up and keeps atoms apart on screen", {
  m <- library_molecule("cyclohexane")
  m <- molecule(m$symbol, m$x, m$y, m$z)                       # C3 axis along z
  X <- as.matrix(m[c("x", "y", "z")])
  minproj <- function(b) min(stats::dist(X %*% matrix(b, 4)[1:3, 1:2]))
  w3 <- Ouroboros:::.finalise_view(NGLVieweR_mole(m))
  ws <- Ouroboros:::.finalise_view(NGLVieweR_mole(m, view = "spread"))
  bs <- matrix(ws$x$ouroboros$view$basis, 4)[1:3, 1:3]
  # the C3 axis (z) is screen up, seen from 10-35 degrees above
  el <- asin(abs(bs[3, 3])) * 180 / pi
  expect_gte(el, 10 - 1e-6); expect_lte(el, 35 + 1e-6)
  expect_equal(abs(bs[3, 2]), cos(el * pi / 180), tolerance = 1e-6)
  # the three-quarter view looks almost along the C3 axis; the spread view
  # separates the atoms better
  expect_gt(minproj(ws$x$ouroboros$view$basis), minproj(w3$x$ouroboros$view$basis) + 0.2)
  expect_null(ws$x$ouroboros$view$tilt_used)
})

test_that("the spread view leaves planar molecules and views with surfaces three-quarter", {
  w3 <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar()))
  ws <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar(), view = "spread"))
  expect_equal(ws$x$ouroboros$view$basis, w3$x$ouroboros$view$basis)
  wl <- NGLVieweR_mole(chair(), view = "spread") |>
    addCube(lobe_cube(), isolevel = 0.1, name = "lobes")
  wl3 <- NGLVieweR_mole(chair()) |> addCube(lobe_cube(), isolevel = 0.1, name = "lobes")
  expect_equal(Ouroboros:::.finalise_view(wl)$x$ouroboros$view$basis,
               Ouroboros:::.finalise_view(wl3)$x$ouroboros$view$basis)
})

test_that("the spread view points the lone end up (ammonia: N up)", {
  m <- molecule(c("N", "H", "H", "H"), x = c(0, 0.94, -0.47, -0.47),
                y = c(0, 0, 0.814, -0.814), z = c(0.11, -0.27, -0.27, -0.27))
  ws <- Ouroboros:::.finalise_view(NGLVieweR_mole(m, view = "spread"))
  B <- matrix(ws$x$ouroboros$view$basis, 4)[1:3, 1:3]
  y <- as.matrix(m[c("x", "y", "z")]) %*% B[, 2]
  expect_equal(which.max(y), 1)
})


test_that("a numeric view is used as given, turned by rotate, with a zoom fit", {
  B <- cbind(c(0, 1, 0), c(0, 0, 1), c(1, 0, 0))
  w <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar(), view = B))
  expect_equal(matrix(w$x$ouroboros$view$basis, 4)[1:3, 1:3], B, tolerance = 1e-12)
  expect_false(is.null(w$x$ouroboros$view$fit))
  # the same as 16 numbers
  b16 <- c(B[, 1], 0, B[, 2], 0, B[, 3], 0, 0, 0, 0, 1)
  w16 <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar(), view = b16))
  expect_equal(c(w16$x$ouroboros$view$basis), b16, tolerance = 1e-12)
  # rotate turns the given basis; tilt is ignored
  wr <- Ouroboros:::.finalise_view(NGLVieweR_mole(water_planar(), view = B, rotate = c(0, 30, 0),
                                                  tilt = 60))
  expect_equal(c(wr$x$ouroboros$view$basis), Ouroboros:::.rotate_basis(b16, c(0, 30, 0)),
               tolerance = 1e-12)
  expect_error(NGLVieweR_mole(water_planar(), view = diag(2)), "3 x 3")
  expect_error(NGLVieweR_mole(water_planar(), view = 2 * diag(3)), "orthonormal")
})
