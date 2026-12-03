test_that("material presets give NGL parameters", {
  g <- ngl_material("glass")
  expect_identical(g$opacity, 0.35)
  expect_false(g$depthWrite)
  expect_identical(g$side, "front")
  expect_identical(ngl_material("glass", opacity = 0.5)$opacity, 0.5)
  expect_identical(ngl_material(), list())
  expect_identical(ngl_material(list(roughness = 0.2), metalness = 1),
                   list(roughness = 0.2, metalness = 1))
  expect_error(ngl_material("velvet"))
  expect_true(all(c("glass", "tinted_glass", "glaze", "mineral", "frosted", "glossy",
                    "matte", "metal", "polished_metal", "gilded") %in% ngl_materials()))
})

test_that("surface themes give colours and materials for both signs", {
  th <- surface_theme("cobalt_ruby")
  expect_identical(th$color, c("#0E00D9", "#AA0119"))
  expect_identical(th$material[[1]]$opacity, 0.8)
  expect_identical(th$material[[1]]$roughness, 0.1)
  expect_identical(ngl_material("mineral")$roughness, 0.4)
  expect_false(th$material[[1]]$depthWrite)
  eg <- surface_theme("egyptian_turquoise")
  expect_identical(eg$material[[2]]$metalness, 0.65)              # gold (negative)
  expect_identical(eg$material[[1]]$opacity, 1)                  # mineral (positive)
  expect_identical(eg$color, c("#2F71A3", "#F5CB45"))
  expect_identical(surface_theme("egyptian_smalt")$color[1], "#001A99")
  expect_false(any(c("egyptian_lapis", "red_turquoise") %in% surface_themes()))
  expect_true(all(c("orange_turquoise", "red_green", "green_orange", "violet_yellow") %in%
                    surface_themes()))
  expect_identical(surface_theme("red_green")$color, c("#1B7837", "#B2182B"))
  expect_identical(surface_theme("red_green")$material[[1]], list())       # opacity 0.6 (default)
  rl <- surface_theme("red_lightblue")
  expect_identical(rl$color, c("#2166AC", "#B2182B"))
  expect_identical(rl$material[[2]], list(opacity = 0.85))
  expect_identical(surface_theme("green")$color, rep("#1B7837", 2))
  # the colder colour is the positive one
  expect_identical(surface_theme("green_orange")$color, c("#1B9E77", "#D95F02"))
  expect_identical(surface_theme("orange_turquoise")$color, c("#67A9CF", "#E66101"))
  expect_identical(surface_theme("green")$material[[1]]$opacity, 0.5)
  expect_length(surface_themes(), 10)
  expect_identical(surface_theme("violet_yellow")$color, c("#7570B3", "#E6AB02"))
  expect_identical(surface_theme("green_orange")$material[[1]], list())
  own <- surface_theme(list(color = c("gold", "navy"), material = c("metal", "glass")))
  expect_identical(own$material[[2]]$opacity, 0.35)
  one <- surface_theme(list(color = c("gold", "navy"), material = "matte"))
  expect_identical(one$material[[1]], one$material[[2]])
  expect_error(surface_theme(list(color = "gold")), "two colours")
})

test_that("surfaces take theme, material, opacity and param in that order", {
  reps <- .surface_reps(0.05, "both", NULL, NULL, "orb", list(), NULL, "egyptian_smalt")
  expect_identical(reps[[2]]$param$color, "#F5CB45")
  expect_identical(reps[[2]]$param$metalness, 0.65)
  expect_identical(reps[[2]]$param$opacity, 1)                   # gilded (negative)
  expect_identical(reps[[1]]$param$opacity, 1)                   # mineral (positive)
  r0 <- .surface_reps(0.05, "both", NULL, NULL, "orb", list(), "metal", NULL)
  expect_identical(r0[[1]]$param$opacity, 0.6)                   # metal has none
  expect_true(reps[[2]]$param$negateIsolevel)
  r2 <- .surface_reps(0.05, "both", NULL, 0.9, "orb", list(roughness = 0.5), "glass",
                      "cobalt_ruby")
  expect_identical(r2[[1]]$param$opacity, 0.9)                   # explicit opacity
  expect_identical(r2[[1]]$param$roughness, 0.5)                 # param last
  expect_identical(r2[[2]]$param$color, "#AA0119")
  # defaults are unchanged
  d <- .surface_reps(0.05)
  expect_identical(d[[1]]$param$opacity, 0.6)
  expect_identical(d[[1]]$param$color, "blue")
  expect_null(d[[1]]$param$roughness)
  # through addCube
  w <- NGLVieweR_mole(water()) |> addCube(toy_cube_text(), isolevel = 0.1, theme = "cobalt_ruby")
  act <- w$x$ouroboros$actions[[1]]
  expect_identical(vapply(act$representations, function(r) r$param$color, ""),
                   c("#0E00D9", "#AA0119"))
  w2 <- NGLVieweR_mole(water()) |> addCube(toy_cube_text(), isolevel = 0.1,
                                           color = c("gold", "navy"), opacity = 0.4,
                                           material = c("metal", "glass"))
  p2 <- lapply(w2$x$ouroboros$actions[[1]]$representations, `[[`, "param")
  expect_identical(c(p2[[1]]$color, p2[[2]]$color), c("gold", "navy"))
  expect_identical(c(p2[[1]]$opacity, p2[[2]]$opacity), c(0.4, 0.4))
  expect_identical(p2[[1]]$metalness, 0.6)
  expect_false(p2[[2]]$depthWrite)
})

test_that("molecules and structures take a material", {
  w <- NGLVieweR_mole(water(), material = "glass")
  p <- w$x$structures[[1]]$addRepresentation$values[[1]]
  expect_identical(p$opacity, 0.35)
  expect_identical(p$roughness, 0.05)
  w2 <- NGLVieweR_mole(water(), material = "glass", param = list(opacity = 0.8))
  expect_identical(w2$x$structures[[1]]$addRepresentation$values[[1]]$opacity, 0.8)
  w3 <- NGLVieweR_mole(water()) |> addMole(water(), material = "metal")
  expect_identical(w3$x$structures[[2]]$addRepresentation$values[[1]]$metalness, 0.6)
  s <- read_structure(write_pdb(water()))
  ws <- NGLVieweR_structure(s, material = "frosted")
  ps <- ws$x$structures[[1]]$addRepresentation$values[[1]]
  expect_identical(c(ps$sele, ps$colorScheme), c("polymer", "chainname"))
  expect_identical(ps$roughness, 0.7)
  wa <- addStructure(ws, s, material = "glossy")
  expect_identical(wa$x$ouroboros$actions[[1]]$representations[[1]]$param$roughness, 0.15)
  # defaults unchanged
  expect_null(NGLVieweR_mole(water())$x$structures[[1]]$addRepresentation$values[[1]]$opacity)
})

test_that("colour scales follow the potential and density conventions", {
  expect_identical(color_scales(), c("rwb", "gaussview"))
  expect_identical(color_scale(), c("red", "white", "blue"))
  expect_identical(color_scale("rwb", "density"), c("blue", "white", "red"))
  g <- color_scale("gaussview")
  expect_length(g, 9)
  expect_identical(g[c(1, 5, 9)], c("#FF0000", "#00FF00", "#0000FF"))  # red, green (0), blue
  expect_identical(color_scale("gaussview", "density"), rev(g))
  expect_error(color_scale("viridis"))
  expect_identical(.resolve_scale("rwb"), I(c("red", "white", "blue")))
  expect_identical(.resolve_scale("roygb"), "roygb")                    # NGL names pass
  expect_identical(.resolve_scale(c("black", "white")), I(c("black", "white")))
})
