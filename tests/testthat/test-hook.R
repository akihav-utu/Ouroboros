# The render hook is JavaScript; these tests run it with Node.js against a
# mock NGL stage (tests/testthat/hook-mock.js). They check the actions the
# R functions write and what the hook does with them, not the rendering.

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


test_that("the hook sets clipDist = 0 unless stageParameters() sets it", {
  w <- NGLVieweR_mole(water())
  expect_true(w$x$ouroboros$hook)
  expect_length(w$jsHooks$render, 1)
  r <- run_hook(w)
  expect_equal(r$setParameters[[1]]$clipDist, 0)
  r2 <- run_hook(NGLVieweR::stageParameters(w, clipDist = 5))
  expect_length(r2$setParameters, 0)
  r3 <- run_hook(NGLVieweR::stageParameters(w, backgroundColor = "white"))
  expect_equal(r3$setParameters[[1]]$clipDist, 0)
})

test_that("the hook is registered once per widget", {
  w <- NGLVieweR_mole(water()) |> addMole(water()) |> addCube(toy_cube_text())
  expect_length(w$jsHooks$render, 1)
})

test_that("volumes are loaded by the hook with named surfaces", {
  w <- NGLVieweR_mole(water()) |> addCube(toy_cube_text(), isolevel = 0.1, name = "orb")
  expect_length(w$x$structures, 1)
  r <- run_hook(w)
  expect_equal(r$loadFile[[1]]$ext, "cube")
  expect_equal(r$loadFile[[1]]$head, "toy cube\nvalues i + ")
  surf <- Filter(function(p) p$type == "surface", r$reps)
  expect_length(surf, 2)
  expect_equal(vapply(surf, function(p) p$param$name, ""), c("orb", "orb"))
  expect_equal(surf[[2]]$param$negateIsolevel, TRUE)
  expect_length(r$errors, 0)
})

test_that("addAtomValues() colours atoms and labels them", {
  w <- NGLVieweR_mole(water()) |>
    addAtomValues(c(-0.8, 0.4, 0.4), palette = c("red", "white", "blue"))
  r <- run_hook(w)
  rgb <- grDevices::colorRamp(c("red", "white", "blue"))((c(-0.8, 0.4, 0.4) + 0.8) / 1.6)
  expected <- round(rgb[, 1]) * 65536 + round(rgb[, 2]) * 256 + round(rgb[, 3])
  expect_equal(unlist(r$schemes[[1]]$colors[1:3]), expected)
  expect_equal(unlist(r$schemes[[1]]$colors[1]), 16711680)
  expect_equal(r$schemes[[1]]$colors[[4]], Ouroboros:::.color_int("grey"))
  expect_true(all(vapply(r$hidden, function(h) identical(h$visible, FALSE), TRUE)))
  types <- vapply(r$reps, function(p) p$type, "")
  expect_true("label" %in% types)
  lab <- r$reps[[which(types == "label")]]$param$labelText
  expect_equal(unlist(lab), c(`0` = "-0.80", `1` = "+0.40", `2` = "+0.40"))
  expect_error(addAtomValues(NGLVieweR_mole(water()), 1:2), "3 atoms")
  expect_error(addAtomValues(NGLVieweR_mole(water()), 1:3, structure = 2), "1 to 1")
})

test_that("the mep action colours the density by the potential", {
  w <- NGLVieweR_mole(water())
  w <- Ouroboros:::.add_action(w, list(type = "mep", name = "mep",
                                       density = paste(toy_cube_text(), collapse = "\n"),
                                       potential = paste(toy_cube_text(), collapse = "\n"),
                                       param = list(isolevel = 0.002, colorScale = "rwb")))
  r <- run_hook(w)
  expect_length(r$loadFile, 2)
  s <- Filter(function(p) p$type == "surface", r$reps)[[1]]
  expect_equal(s$param$colorScheme, "volume")
  expect_equal(s$param$colorVolume, "mep potential")
  expect_equal(s$comp, "mep")
})

test_that("addTrajectory() sends a multi-model PDB played by NGL", {
  frames <- normal_mode_frames(water(), rbind(c(0, 0, -0.07), c(0, 0.42, 0.56),
                                              c(0, -0.42, 0.56)), nframes = 4)
  w <- NGLVieweR_mole(water(), representation = NULL) |>
    addTrajectory(frames, timeout = 80, direction = "bounce")
  a <- w$x$ouroboros$actions[[1]]
  expect_equal(lengths(regmatches(a$data, gregexpr("MODEL", a$data))), 4)
  r <- run_hook(w)
  expect_true(r$loadFile[[1]]$asTrajectory)
  expect_equal(r$players[[1]]$params$timeout, 80)
  expect_equal(r$players[[1]]$params$direction, "bounce")
  expect_gte(r$autoView, 1)
})

test_that("a new render stops the actions of an older one", {
  w <- NGLVieweR_mole(water()) |> addCube(toy_cube_text())
  r <- run_hook(w, "rerender")
  expect_length(r$loadFile, 1)
  expect_length(Filter(function(p) p$type == "surface", r$reps), 2)
})

test_that("NGLVieweR_mole() turns the view to the principal axes", {
  b <- Ouroboros:::.view_basis(water())
  B <- matrix(b, 4, 4)[1:3, 1:3]
  expect_equal(crossprod(B), diag(3), tolerance = 1e-12)
  expect_equal(det(B), 1, tolerance = 1e-12)
  # the rotation t(B) puts the largest spread on x and the smallest on z
  X <- sweep(as.matrix(water()[c("x", "y", "z")]), 2,
             colMeans(as.matrix(water()[c("x", "y", "z")])))
  v <- apply(X %*% B, 2, var)
  expect_equal(order(v, decreasing = TRUE), 1:3)
  expect_equal(v[3], 0, tolerance = 1e-12)
  expect_null(Ouroboros:::.view_basis(molecule("He", 0, 0, 0)))
  # face-on: the principal axes as they are
  r <- run_hook(NGLVieweR_mole(water(), view = "face"))
  expect_equal(unlist(r$align[[1]]), b, tolerance = 1e-12)
  expect_equal(r$autoView, 1)
  # default three-quarter view: the same axes tilted 25 degrees about screen x
  r <- run_hook(NGLVieweR_mole(water()))
  expect_equal(unlist(r$align[[1]]), Ouroboros:::.rotate_basis(b, c(25, 0, 0)), tolerance = 1e-12)
  expect_null(NGLVieweR_mole(water(), orient = FALSE)$x$ouroboros$view$basis)
})

test_that("the view is fitted again after volumes are loaded", {
  w <- NGLVieweR_mole(water(), orient = FALSE) |> addCube(toy_cube_text())
  expect_true(w$x$ouroboros$view$autoView)
  r <- run_hook(w)
  # NGL's autoView, then the exact zoom fit of NGLVieweR_mole()
  expect_equal(unlist(r$order), c("load", "autoView", "zoomMove"))
  w2 <- NGLVieweR_mole(water()) |> addCube(toy_cube_text())
  r2 <- run_hook(w2)
  expect_equal(unlist(r2$order), c("load", "align", "autoView", "zoomMove"))
  # without volumes and orientation the zoom is still fitted once
  r3 <- run_hook(NGLVieweR_mole(water(), orient = FALSE))
  expect_equal(r3$autoView, 1)
  expect_length(r3$zoomMove, 1)
})

test_that("atom value labels have a fixed small size", {
  r <- run_hook(NGLVieweR_mole(water()) |> addAtomValues(c(-0.8, 0.4, 0.4)))
  lab <- Filter(function(p) p$type == "label", r$reps)[[1]]$param
  expect_equal(lab$radiusType, "size")
  expect_equal(lab$radiusSize, 0.5)
  r2 <- run_hook(NGLVieweR_mole(water()) |>
                   addAtomValues(c(-0.8, 0.4, 0.4), label_param = list(radiusSize = 0.3)))
  lab2 <- Filter(function(p) p$type == "label", r2$reps)[[1]]$param
  expect_equal(lab2$radiusSize, 0.3)
})

test_that("addCube() warns when the surface reaches the grid edge", {
  cb <- read_cube(toy_cube_text())   # values 111 to 432 everywhere
  expect_warning(addCube(NGLVieweR_mole(water()), cb, isolevel = 200), "edge of the grid")
  expect_no_warning(addCube(NGLVieweR_mole(water()), cb, isolevel = 1000))
})

test_that("a gallery draws every item in one viewer and keeps pictures", {
  cb <- read_cube(toy_cube_text())
  items <- lapply(1:3, function(i) Ouroboros:::.gallery_item(
    sprintf("item %d", i), caption = sprintf("caption %d", i),
    components = list(suppressWarnings(Ouroboros:::.gallery_volume(cb, isolevel = 1000)),
                      Ouroboros:::.gallery_molecule(water()))))
  base <- NGLVieweR_mole(water())
  g <- Ouroboros:::.gallery(base, items, ncol = 2, hide_base = TRUE)
  expect_s3_class(g, "shiny.tag.list")
  w <- g[[1]]
  a <- w$x$ouroboros$actions[[1]]
  expect_equal(a$type, "gallery")
  expect_equal(a$container, g[[2]]$attribs$id)
  # items inherit the base view basis
  expect_equal(as.numeric(a$items[[2]]$basis), as.numeric(w$x$ouroboros$view$basis))
  r <- run_hook(w)
  expect_equal(r$images, 3)
  expect_identical(unlist(r$antialias), rep(TRUE, 3))        # ordinary pictures: anti-aliased
  expect_equal(r$gallery$container, a$container)
  expect_equal(r$gallery$ncolCss, "repeat(2, 1fr)")
  expect_equal(vapply(r$gallery$cells, `[[`, "", "title"), c("item 1", "item 2", "item 3"))
  expect_equal(vapply(r$gallery$cells, `[[`, "", "src"), c("blob:1", "blob:2", "blob:3"))
  expect_match(r$gallery$status, "Click a picture")
  # 3 pictures + the final interactive view, 2 components each
  expect_equal(length(r$loadFile), 8)
  expect_equal(r$removed, 6)
  expect_equal(r$gallery$cells[[1]]$outline, "2px solid #2166ac")
  expect_true(any(vapply(r$hidden, function(h) identical(h$visible, FALSE), TRUE)))
  # pictures are taken after each item is loaded and aligned
  ord <- unlist(r$order)
  # each item: loaded, turned to its basis, fitted (autoView + exact zoom), pictured
  expect_equal(ord[1:6], c("load", "load", "align", "autoView", "zoomMove", "image"))
  expect_length(r$errors, 0)
})

test_that("addStructure() and the focus action are run by the hook", {
  s <- read_structure(write_pdb(water()))
  w <- NGLVieweR_structure(s) |> addStructure(s, representation = "licorice", name = "copy")
  w <- .add_action(w, list(type = "focus", sele = "1:A", duration = 0))
  r <- run_hook(w)
  expect_length(r$errors, 0)
  expect_equal(r$loadFile[[1]]$name, "copy")
  expect_equal(r$loadFile[[1]]$ext, "pdb")
  types <- vapply(Filter(function(p) p$comp == "copy", r$reps), function(p) p$type, "")
  expect_equal(types, c("licorice", "ball+stick"))
  expect_equal(r$focus[[1]]$sele, "1:A")
  expect_equal(r$focus[[1]]$comp, "structure 1")
})

test_that("the hook binds axis-locked and in-plane rotation and a reset key", {
  s <- read_structure(write_pdb(water()))
  r <- run_hook(NGLVieweR_structure(s, orient = FALSE), "controls")
  expect_length(r$errors, 0)
  expect_true(all(c("drag-right", "drag-alt-left", "drag-alt-right") %in% unlist(r$mouseAdd)))
  expect_true("r" %in% unlist(r$keyAdd))
  # molecule axes (identity rotation, no basis): first drag about y
  expect_equal(unlist(r$turns[[1]]$axis), c(0, 1, 0))
  expect_equal(r$turns[[1]]$angle, -0.2)
  expect_equal(unlist(r$turns[[2]]$axis), c(0, 1, 0))     # axis kept during the drag
  expect_equal(abs(unlist(r$turns[[3]]$axis)), c(1, 0, 0)) # new drag: vertical
  expect_equal(abs(r$turns[[3]]$angle), 0.2)
  expect_equal(unlist(r$zRotate[[1]]), c(3, 4))           # right drag: in-plane
  expect_equal(unlist(r$turns[[4]]$axis), c(0, 0, 1))
  expect_equal(unlist(r$align[[1]]), c(1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1))
  expect_true(300 %in% unlist(r$autoViewArgs))

  # screen axes: NGL's own trackball rotation, one component at a time
  r2 <- run_hook(setControls(NGLVieweR_structure(s, orient = FALSE), axes = "screen"), "controls")
  expect_equal(unlist(r2$rotate[[1]]), c(10, 0))
  expect_equal(unlist(r2$rotate[[2]]), c(0, 0))
  expect_equal(unlist(r2$rotate[[3]]), c(0, 10))
  # the reset restores the principal-axes view of NGLVieweR_mole()
  w <- setControls(NGLVieweR_mole(water()), reset_key = "0")
  r3 <- run_hook(w, "controls")
  expect_true("0" %in% unlist(r3$keyAdd))
  expect_equal(unlist(r3$align[[1]]), as.numeric(w$x$ouroboros$view$basis))
  # off
  r4 <- run_hook(setControls(NGLVieweR_structure(s), enabled = FALSE), "controls")
  expect_length(r4$mouseAdd, 0)
  r5 <- run_hook(setControls(NGLVieweR_structure(s), axis_lock = NULL, plane_rotation = FALSE,
                             reset_key = NULL), "controls")
  expect_length(r5$mouseAdd, 0)
  expect_length(r5$keyAdd, 0)
})

test_that("setControls checks its arguments", {
  w <- NGLVieweR_mole(water())
  expect_identical(setControls(w, axis_lock = "Shift")$x$ouroboros$controls$axisLock, "shift")
  expect_warning(setControls(w, axis_lock = "ctrl"), "translation")
  expect_error(setControls(w, reset_key = "rr"), "single character")
  expect_error(setControls(w, axis_lock = "hyper"))
  expect_false(setControls(w, axis_lock = FALSE)$x$ouroboros$controls$axisLock)
})

test_that("gallery items can hold animations, played only when an item is shown", {
  frames <- normal_mode_frames(water(), matrix(c(0, 0, 0, 0, 0.5, 0, 0, -0.5, 0), 3, 3,
                                               byrow = TRUE), nframes = 6)
  items <- lapply(1:3, function(k) .gallery_item(
    paste("mode", k), components = list(.gallery_trajectory(frames, name = "mode"))))
  g <- .gallery(NGLVieweR_mole(water()), items, hide_base = TRUE)
  r <- run_hook(g[[1]])
  expect_length(r$errors, 0)
  expect_equal(r$images, 3)                       # one picture per item
  traj <- Filter(function(l) isTRUE(l$asTrajectory), r$loadFile)
  expect_length(traj, 4)                          # 3 pictures + the item shown at the end
  expect_length(r$players, 1)                     # only the shown item animates
  expect_equal(r$players[[1]]$params$timeout, 50)
})

test_that("a toggle that starts hidden also hides components loaded later", {
  # cubes load asynchronously, after the toggle action has run
  w <- NGLVieweR_mole(water()) |>
    addCube(toy_cube_text(), name = "orb") |>
    addVisibilityToggle("orbital", names = "orb", visible = FALSE)
  r <- run_hook(w)
  expect_length(r$errors, 0)
  expect_identical(unlist(r$buttons), "Show orbital")
  hid <- Filter(function(h) identical(h$comp, "orb"), r$hidden)
  expect_true(length(hid) > 0)
  expect_false(hid[[length(hid)]]$visible)        # the last word is: hidden
})

test_that("NGLVieweR_gallery() combines whole viewers in one viewer", {
  views <- list(
    charges = NGLVieweR_mole(water()) |> addAtomValues(c(-0.8, 0.4, 0.4)) |>
      addDipole(c(0, 0, -1.9), origin = c(0, 0, 0)),
    orbital = NGLVieweR_mole(water()) |> addCube(toy_cube_text(), name = "orb") |>
      addVisibilityToggle("orbital", names = "orb"))
  g <- NGLVieweR_gallery(views, captions = c("ESP charges", "a cube"))
  expect_s3_class(g, "shiny.tag.list")
  w <- g[[1]]
  a <- w$x$ouroboros$actions
  expect_length(a, 1)                                # only the gallery itself
  expect_equal(a[[1]]$type, "gallery")
  expect_true(a[[1]]$hideBase)
  it <- a[[1]]$items
  expect_equal(vapply(it, `[[`, "", "title"), c("charges", "orbital"))
  expect_equal(vapply(it[[1]]$actions, `[[`, "", "type"), c("atomColors", "shape"))
  expect_equal(it[[1]]$structures[[1]]$ext, "sdf")
  expect_equal(it[[1]]$structures[[1]]$representations[[1]]$type, "ball+stick")
  # each item has its own view, as the separate viewer would have
  expect_equal(as.numeric(it[[2]]$basis),
               as.numeric(views$orbital$preRenderHook(views$orbital)$x$ouroboros$view$basis))
  expect_false(is.null(it[[2]]$fit))
  r <- run_hook(w)
  expect_length(r$errors, 0)
  expect_equal(r$images, 2)
  expect_equal(vapply(r$gallery$cells, `[[`, "", "caption"), c("ESP charges", "a cube"))
  # 2 pictures + the first view again: its structure each time, the cube once
  sdf <- Filter(function(l) identical(l$ext, "sdf"), r$loadFile)
  expect_length(sdf, 3)
  expect_length(Filter(function(l) identical(l$ext, "cube"), r$loadFile), 1)
  # everything an item added (structure, dipole shape; structure, cube) is
  # removed before the next one is drawn
  expect_equal(r$removed, 4)
  expect_length(r$shapes, 2)                         # the dipole, drawn twice
  expect_true(length(r$schemes) >= 2)                # atom colours, drawn twice
  expect_identical(unlist(r$buttons), "Hide orbital")
})

test_that("NGLVieweR_gallery() checks its views", {
  expect_error(NGLVieweR_gallery(list()), "at least one")
  expect_error(NGLVieweR_gallery(list(1)), "NGLVieweR widget")
  v <- NGLVieweR_mole(water())
  expect_error(NGLVieweR_gallery(list(v, v), start = 3), "start")
  expect_warning(NGLVieweR_gallery(list(addVisibilityToggle(v, "water", structure = 1))),
                 "toggles of structures")
  g <- NGLVieweR_gallery(v)
  expect_equal(g[[1]]$x$ouroboros$actions[[1]]$items[[1]]$title, "view 1")
})

test_that("addSignToggle() swaps the colours of the two signs of named surfaces", {
  w <- NGLVieweR_mole(water()) |>
    addCube(toy_cube_text(), name = "orb", color = c("#2166ac", "#b2182b")) |>
    addSignToggle(names = "orb", colors = c("#2166ac", "#b2182b"), titles = c("blue", "red"))
  a <- w$x$ouroboros$actions[[2]]
  expect_identical(a$type, "signcolors")
  expect_identical(as.character(a$colors), c("#2166ac", "#b2182b"))
  expect_error(addSignToggle(w, "orb", colors = "red"), "two colours")
  r <- run_hook(w)
  expect_length(r$errors, 0)
  expect_true("Positive: blue" %in% unlist(r$buttons))
  # not swapped: the positive surface keeps the first colour, the negative the second
  p <- Filter(function(q) identical(q$comp, "orb") && !is.null(q$param$color), r$reprParams)
  cols <- vapply(p, function(q) q$param$color, "")
  expect_true(all(c("#2166ac", "#b2182b") %in% cols))
  # after a click: the button names red, and the last colours set are swapped
  r2 <- run_hook(w, "toggle")
  expect_identical(unlist(r2$buttonsAfter), "Positive: red")
  p2 <- Filter(function(q) identical(q$comp, "orb") && !is.null(q$param$color), r2$reprParams)
  last <- vapply(utils::tail(p2, 2), function(q) q$param$color, "")
  expect_identical(last, c("#b2182b", "#2166ac"))          # positive surface first
})

test_that("frontOnly adds a depth-only copy of a surface; without it nothing changes", {
  w <- NGLVieweR_mole(water()) |>
    addCube(toy_cube_text(), name = "orb", sign = "positive", param = list(frontOnly = TRUE))
  r <- run_hook(w)
  expect_length(r$errors, 0)
  reps <- Filter(function(q) identical(q$comp, "orb"), r$reps)
  expect_length(reps, 2)
  depth <- Filter(function(q) isTRUE(grepl(" depth$", q$param$name %||% "")), reps)
  expect_length(depth, 1)
  expect_equal(depth[[1]]$param$opacity, 0.99)   # transparent pass: after all opaque objects
  expect_true(isTRUE(depth[[1]]$param$depthWrite))
  # and before NGL's transparent surfaces (render order 3)
  ro <- Filter(function(q) identical(q$comp, "orb"), r$renderOrders)
  expect_true(2.5 %in% unlist(ro[[1]]$orders))
  # the depth copy (found one group deeper, as in a two-sided transparent
  # surface) writes no colour; the coloured surface does
  expect_identical(sort(unlist(ro[[1]]$colorWrite)), c(FALSE, TRUE))
  expect_true(all(vapply(reps, function(q) is.null(q$param$frontOnly), NA)))  # not passed to NGL
  w0 <- NGLVieweR_mole(water()) |> addCube(toy_cube_text(), name = "orb", sign = "positive")
  expect_length(Filter(function(q) identical(q$comp, "orb"), run_hook(w0)$reps), 1)
})

test_that("a gallery takes a picture with a frontOnly surface once its depth copy is ready", {
  cb <- read_cube(toy_cube_text())
  items <- lapply(1:2, function(i) Ouroboros:::.gallery_item(
    sprintf("item %d", i),
    components = list(suppressWarnings(Ouroboros:::.gallery_volume(
      cb, isolevel = 1000, sign = "positive", param = list(frontOnly = TRUE))))))
  g <- Ouroboros:::.gallery(NGLVieweR_mole(water()), items, ncol = 2, hide_base = TRUE)
  r <- run_hook(g[[1]])
  expect_length(r$errors, 0)
  expect_equal(r$images, 2)
  # every picture still follows its item's load and fit
  expect_equal(sum(unlist(r$order) == "image"), 2)
  # taken by the live-view path (no supersampling), so sticks inside survive
  expect_identical(unlist(r$antialias), c(FALSE, FALSE))
})

test_that("the bond-order button sets multipleBond on stick representations", {
  m <- molecule(c("C", "O"), c(0, 0), c(0, 0), c(0, 1.21),
                bonds = data.frame(from = 1, to = 2, order = 2))
  w <- NGLVieweR_mole(m) |> addBondOrderToggle()
  a <- w$x$ouroboros$actions[[length(w$x$ouroboros$actions)]]
  expect_identical(a$type, "bondorder")
  expect_identical(a$style, "symmetric")
  # in a gallery (the items' representations are made by the hook)
  res <- run_hook(NGLVieweR_gallery(list(co = w))[[1]])
  expect_true("Hide multiple bonds" %in% unlist(res$buttons))
  mb <- Filter(function(p) !is.null(p$param$multipleBond), res$reprParams)
  expect_gte(length(mb), 1)
  expect_identical(mb[[1]]$param$multipleBond, "symmetric")
  w0 <- NGLVieweR_mole(m) |> addBondOrderToggle(visible = FALSE)
  res0 <- run_hook(NGLVieweR_gallery(list(co = w0))[[1]])
  mb0 <- Filter(function(p) !is.null(p$param$multipleBond), res0$reprParams)
  expect_identical(mb0[[1]]$param$multipleBond, "off")
  expect_true("Show multiple bonds" %in% unlist(res0$buttons))
  expect_error(addBondOrderToggle(NGLVieweR_mole(m), style = "dashed"))
})

test_that("the zoom is fitted again when the viewer is resized, unless zoomed by hand", {
  m <- molecule(c("N", "N"), c(0, 0), c(0, 0), c(0, 1.1),
                bonds = data.frame(from = 1, to = 2, order = 3))
  w <- Ouroboros:::.finalise_view(NGLVieweR_mole(m))
  res <- run_hook(w, "resize")
  expect_equal(res$resized, 1)
  expect_gt(length(res$zoomMove), res$zoomMoveBefore)
  f <- w$x$ouroboros$view$fit
  d600 <- fit_distance(f$points, f$fill, aspect = 600 / 450)
  expect_equal(res$zoomMove[[length(res$zoomMove)]]$zoom, -d600, tolerance = 1e-6)
  res2 <- run_hook(w, "resize-zoomed")
  expect_equal(length(res2$zoomMove), res2$zoomMoveBefore)
})

test_that("the style button switches ball+stick and spacefill, and the zoom follows", {
  m <- molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572), c(0.1173, -0.4692, -0.4692))
  w <- NGLVieweR_mole(m) |> addStyleToggle()
  ar <- w$x$structures[[1]]$addRepresentation
  expect_equal(unlist(ar$type), c("ball+stick", "spacefill"))
  expect_false(ar$values[[2]]$visible)
  wf <- Ouroboros:::.finalise_view(w)
  f <- wf$x$ouroboros$view$fit
  expect_equal(matrix(f$styles$spacefill, 4)[4, ], c(1.52, 1.1, 1.1))
  expect_equal(matrix(f$styles$`ball+stick`, 4)[4, ], rep(0.3, 3))
  g <- NGLVieweR_gallery(list(water = w))[[1]]
  res <- run_hook(g)
  expect_true("style: ball+stick" %in% unlist(res$buttons))
  # click the style button (the first one): spacefill, zoomed out to its radii
  res2 <- run_hook(g, "toggle")
  expect_true("style: spacefill" %in% unlist(res2$buttonsAfter))
  dsf <- fit_distance(f$styles$spacefill, f$fill)
  expect_equal(res2$zoomMove[[length(res2$zoomMove)]]$zoom, -dsf, tolerance = 1e-6)
  expect_error(addStyleToggle(NGLVieweR_mole(m), styles = "spacefill"), "at least two")
})
