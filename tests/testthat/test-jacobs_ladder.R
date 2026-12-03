test_that("plot_jacobs_ladder() lays out rungs and functionals", {
  cols <- c(PBE = "#1f78b4", B3LYP = "#e31a1c", HF = "#7f7f7f", MP2 = "#b15928")
  p <- plot_jacobs_ladder(cols)
  expect_s3_class(p, "ggplot")
  size <- attr(p, "size")
  expect_named(size, c("width", "height"))
  expect_true(size[["width"]] > 3 && size[["width"]] < 7)

  L <- Ouroboros:::.jacobs_ladder_layout(cols, per_line = 2, hf = TRUE)
  expect_equal(L$rungs$rung, c("LDA", "GGA", "meta-GGA", "hybrid", "double hybrid"))
  lab <- L$lab
  # marked functionals: those named in colours (MP2 is not on the ladder)
  expect_setequal(lab$name[!is.na(lab$dot)], c("PBE", "B3LYP", "HF"))
  # every name sits inside its rung's band, right of the ladder
  band <- match(lab$rung, L$rungs$rung)
  expect_true(all(lab$y > band - 1 & lab$y < band))
  expect_true(all(lab$x > 1.2))
  # at most per_line names per line, and names on a line do not overlap
  for (y in unique(lab$y)) {
    g <- lab[lab$y == y, ]
    g <- g[order(g$x), ]
    expect_lte(nrow(g), 2)
    if (nrow(g) > 1) expect_true(all(g$x[-1] > g$x_end[-nrow(g)]))
  }
  expect_true(L$x_lim[2] >= max(lab$x_end))
  # one name per line makes the figure narrower; no HF removes its line
  expect_lt(Ouroboros:::.jacobs_ladder_layout(cols, 1, TRUE)$width, L$width + 1e-9)
  expect_false("HF" %in% Ouroboros:::.jacobs_ladder_layout(cols, 2, FALSE)$lab$name)
})

test_that("plot_jacobs_ladder() accepts ASCII names for r2SCAN and wB97X", {
  L <- Ouroboros:::.jacobs_ladder_layout(c(r2SCAN = "#1f78b4", wB97X = "#e31a1c"),
                                         per_line = 2, hf = TRUE)
  expect_setequal(L$lab$name[!is.na(L$lab$dot)], c("r\u00b2SCAN", "\u03c9B97X"))
})

test_that("plot_jacobs_ladder(interactive = TRUE) gives a fixed-size plotly widget", {
  skip_if_not_installed("plotly")
  w <- plot_jacobs_ladder(c(PBE = "#1f78b4"), interactive = TRUE)
  expect_s3_class(w, "plotly")
  expect_false(w$sizingPolicy$knitr$figure)
  b <- plotly::plotly_build(w)$x
  hov <- unlist(lapply(b$layout$annotations, `[[`, "hovertext"))
  expect_true(any(grepl("PySCF: pbe", hov, fixed = TRUE)))
  expect_equal(length(b$layout$shapes), 5 + 2 + 6)
})
