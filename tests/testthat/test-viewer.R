test_that("NGLVieweR_mole() sends SDF text to NGL", {
  w <- NGLVieweR_mole(water())
  expect_s3_class(w, "NGLVieweR")
  s <- w$x$structures[[1]]
  expect_equal(s$file_ext, "sdf")
  expect_match(s$data, "V2000")
  expect_equal(unlist(s$addRepresentation$type), "ball+stick")
  expect_length(NGLVieweR_mole(water(), representation = NULL)$x$structures[[1]]$addRepresentation$type, 0)
})

test_that("ghost atoms get their own faint representation", {
  g <- molecule(c("O", "H", "X-H"), 0, c(0, 0.76, -0.76), c(0.12, -0.47, -0.47))
  w <- NGLVieweR_mole(g)
  v <- w$x$structures[[1]]$addRepresentation$values
  expect_equal(vapply(v, function(p) p$sele, ""), c("not @2", "@2"))
  expect_equal(v[[2]]$opacity, 0.3)
  expect_null(v[[1]]$opacity)
})

test_that("addMole() adds a second structure", {
  w <- NGLVieweR_mole(water()) |> addMole(water(), "spacefill")
  expect_length(w$x$structures, 2)
  expect_equal(unlist(w$x$structures[[2]]$addRepresentation$type), "spacefill")
})

test_that("addCube() adds positive and negative surfaces as a hook action", {
  w <- NGLVieweR_mole(water()) |> addCube(toy_cube_text(), isolevel = -0.1)
  expect_length(w$x$structures, 1)
  a <- w$x$ouroboros$actions[[1]]
  expect_equal(a$type, "volume")
  expect_match(a$data, "^toy cube")
  reps <- a$representations
  expect_equal(vapply(reps, `[[`, "", "type"), c("surface", "surface"))
  expect_equal(reps[[1]]$param$isolevel, 0.1)
  expect_equal(reps[[1]]$param$color, "blue")
  expect_true(reps[[2]]$param$negateIsolevel)
  expect_equal(reps[[2]]$param$color, "red")
  expect_equal(reps[[1]]$param$name, "cube")
  p <- suppressWarnings(NGLVieweR_mole(water()) |>
    addCube(read_cube(toy_cube_text()), sign = "positive",
            param = list(wireframe = TRUE)))
  rp <- p$x$ouroboros$actions[[1]]$representations
  expect_length(rp, 1)
  expect_true(rp[[1]]$param$wireframe)
})

test_that("addTrajectory() checks the frames", {
  w <- NGLVieweR_mole(water())
  expect_error(addTrajectory(w, list(water(), molecule("H", 0, 0, 0))), "same atoms")
  xyz <- write_xyz(list(water(), water(), water()))
  a <- addTrajectory(w, xyz, play = FALSE)$x$ouroboros$actions[[1]]
  expect_equal(a$nframes, 3)
  expect_false(a$play)
})

test_that("normal_mode_frames() scales the displacement", {
  d <- rbind(c(0, 0, -0.07), c(0, 0.42, 0.56), c(0, -0.42, 0.56))
  f <- normal_mode_frames(water(), d, amplitude = 0.2, nframes = 4)
  expect_length(f, 4)
  expect_equal(f[[1]]$y, water()$y)
  shift <- sqrt((f[[2]]$x - water()$x)^2 + (f[[2]]$y - water()$y)^2 +
                  (f[[2]]$z - water()$z)^2)
  expect_equal(max(shift), 0.2)
  expect_equal(nrow(attr(f[[3]], "bonds")), 2)
})


test_that("addMep() takes a density and a potential cube instead of a calculation", {
  cb <- read_cube(toy_cube_text())
  pot <- cb
  pot$data <- pot$data - mean(pot$data)
  # the toy cube is tiny, so its surface reaches the grid edge (warning)
  w <- suppressWarnings(NGLVieweR_mole(water()) |>
    addMep(NULL, density = cb, potential = pot, isolevel = 200, colorScale = c("red", "white", "blue")))
  a <- w$x$ouroboros$actions[[length(w$x$ouroboros$actions)]]
  expect_identical(a$type, "mep")
  expect_identical(a$param$isolevel, 200)
  dom <- attr(w, "mep_domain")
  expect_length(dom, 2)
  expect_equal(dom[1], -dom[2])
  # a cube file works as well
  f <- tempfile(fileext = ".cube")
  writeLines(toy_cube_text(), f)
  w2 <- suppressWarnings(NGLVieweR_mole(water()) |>
    addMep(density = f, potential = f, isolevel = 200, domain = c(0, 500)))
  expect_equal(attr(w2, "mep_domain"), c(0, 500))
  # errors: other grid, potential without density, density alone
  other <- cb
  other$origin <- other$origin + 1
  expect_error(addMep(NGLVieweR_mole(water()), density = cb, potential = other), "same grid")
  expect_error(addMep(NGLVieweR_mole(water()), potential = cb), "needs 'density'")
  expect_error(addMep(NGLVieweR_mole(water()), density = cb), "give 'potential'")
})
