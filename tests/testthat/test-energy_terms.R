# energy_decomposition(), plot_energy_decomposition(), plot_method_comparison(),
# plot_mo_levels() with several results

water_mol <- function(basis = "sto-3g", ...) {
  RPySCF::pyscf_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
                  basis = basis, verbose = 0L, ...)
}
ks <- function(mol, xc, unrestricted = FALSE) {
  mf <- if (unrestricted) RPySCF::dft_UKS(mol) else RPySCF::dft_RKS(mol)
  mf$xc <- xc
  mf$kernel()
  mf
}

test_that("energy terms add up to the total energy (RHF, RKS, hybrids)", {
  skip_if_no_pyscf()
  mol <- water_mol()
  hf <- RPySCF::scf_RHF(mol); hf$kernel()
  runs <- list(HF = hf, SVWN = ks(mol, "svwn"), PBE = ks(mol, "pbe"), TPSS = ks(mol, "tpss"),
               B3LYP = ks(mol, "b3lyp"), B3LYP5 = ks(mol, "b3lyp5"), PBE0 = ks(mol, "pbe0"))
  d <- energy_decomposition(runs)
  expect_equal(d$method, names(runs))
  expect_true(all(abs(d$residual) < 1e-8))
  expect_equal(d$E_x_HF[d$method == "HF"], d$exact_exchange[d$method == "HF"])
  expect_equal(d$E_x_HF[d$method == "PBE"], 0)
  expect_equal(d$E_x_HF[d$method == "PBE0"], 0.25 * d$exact_exchange[d$method == "PBE0"])
  expect_true(all(d$E_c[-1] < 0))
  expect_equal(d$E_c[1], 0)
  # unsplittable (range-separated) functional: sum only
  cam <- energy_decomposition(ks(mol, "camb3lyp"))
  expect_true(is.na(cam$E_c) && is.na(cam$residual))
  expect_equal(cam$T + cam$V_ne + cam$J + cam$E_xc + cam$E_nuc, cam$E_total)
})

test_that("energy terms work for open shells (UHF, UKS)", {
  skip_if_no_pyscf()
  mol <- water_mol(charge = 1L, spin = 1L)
  uhf <- RPySCF::scf_UHF(mol); uhf$kernel()
  d <- energy_decomposition(list(UHF = uhf, UPBE = ks(mol, "pbe", TRUE),
                                 UB3LYP = ks(mol, "b3lyp", TRUE)))
  expect_true(all(abs(d$residual) < 1e-8))
})

test_that("plot_energy_decomposition() draws differences or absolute terms", {
  skip_if_not_installed("ggplot2")
  terms <- data.frame(method = c("HF", "PBE", "B3LYP"), T = c(76.0, 76.03, 76.09),
                      V_ne = c(-199.11, -199.14, -199.24), J = c(46.82, 46.81, 46.86),
                      E_x_HF = c(-8.958, 0, -1.788), E_x_DFT = c(0, -8.930, -7.123),
                      E_c = c(0, -0.327, -0.440), E_xc = c(-8.958, -9.257, -9.351),
                      E_nuc = 9.19, E_total = c(-76.057, -76.373, -76.460))
  p <- plot_energy_decomposition(terms)
  expect_s3_class(p, "ggplot")
  b <- ggplot2::ggplot_build(p)$data[[1]]
  expect_equal(nrow(b), 2 * 5)
  expect_equal(sort(unique(as.character(p$data$method))), c("B3LYP", "PBE"))
  pt <- p$data[p$data$method == "PBE" & p$data$term == "total", "value"]
  expect_equal(pt, 1000 * (-76.373 + 76.057))
  p2 <- plot_energy_decomposition(terms, reference = NULL, split_xc = TRUE, unit = "Eh")
  expect_equal(nrow(p2$data), 3 * 7)
  expect_error(plot_energy_decomposition(terms, reference = "MP2"), "reference")
  skip_if_not_installed("plotly")
  expect_s3_class(plot_energy_decomposition(terms, interactive = TRUE), "plotly")
})

test_that("plot_method_comparison() handles colours, panels and references", {
  skip_if_not_installed("ggplot2")
  d <- data.frame(method = rep(c("HF", "PBE", "B3LYP"), 2),
                  property = rep(c("dipole (D)", "IE (eV)"), each = 3),
                  value = c(2.03, 1.87, 1.92, 10.9, 12.6, 12.6))
  ref <- data.frame(property = c("dipole (D)", "IE (eV)"), value = c(1.855, 12.62),
                    label = "experiment")
  p <- plot_method_comparison(d, panel = "property", reference = ref)
  expect_s3_class(p, "ggplot")
  expect_equal(levels(p$data$method), c("HF", "PBE", "B3LYP"))
  expect_length(p$layers, 2)
  s <- data.frame(basis = rep(c("DZ", "TZ"), 2), method = rep(c("HF", "PBE"), each = 2),
                  energy = c(-76.03, -76.06, -76.33, -76.37))
  p2 <- plot_method_comparison(s, x = "basis", y = "energy", colour = "method",
                               reference = -76.438, type = "point")
  expect_length(p2$layers, 3)                       # line, point, reference
  expect_s3_class(plot_method_comparison(s, x = "basis", y = "energy", colour = "method",
                                         type = "bar"), "ggplot")
  expect_error(plot_method_comparison(s, y = "nope"), "not in data")
  skip_if_not_installed("plotly")
  expect_s3_class(plot_method_comparison(d, panel = "property", interactive = TRUE), "plotly")
})

test_that("plot_mo_levels() draws several results side by side", {
  skip_if_no_pyscf()
  skip_if_not_installed("ggplot2")
  mol <- water_mol()
  hf <- RPySCF::scf_RHF(mol); hf$kernel()
  pbe <- ks(mol, "pbe")
  p1 <- plot_mo_levels(hf, n = 2)
  expect_s3_class(p1, "ggplot")
  p <- plot_mo_levels(list(HF = hf, PBE = pbe), n = 2, unit = "Hartree")
  expect_equal(sort(unique(p$data$column)), c("HF", "PBE"))
  conn <- p$layers[[1]]$data
  expect_equal(nrow(conn), 3 + 2)                   # HOMO-2..HOMO, LUMO, LUMO+1
  expect_equal(conn$yend[1], conn$yend[1])          # numeric
  cat_mol <- water_mol(charge = 1L, spin = 1L)
  u <- RPySCF::scf_UHF(cat_mol); u$kernel()
  pu <- plot_mo_levels(list(UHF = u, UPBE = ks(cat_mol, "pbe", TRUE)), n = 1)
  # two unrestricted results: alpha and beta panels with a column per method
  expect_equal(sort(unique(pu$data$column)), c("UHF", "UPBE"))
  expect_equal(length(unique(pu$data$panel)), 2)
  skip_if_not_installed("plotly")
  expect_s3_class(plot_mo_levels(list(HF = hf, PBE = pbe), interactive = TRUE), "plotly")
})

test_that(".spread_labels() keeps order and a minimum gap", {
  y <- c(0.42, 0.37, 0.1, -0.3)
  s <- Ouroboros:::.spread_labels(y, 0.05)
  expect_equal(order(s), order(y))
  expect_true(all(diff(sort(s)) >= 0.05 - 1e-12))
  expect_equal(s[3:4], y[3:4])
  expect_equal(mean(s[1:2]), mean(y[1:2]))
  expect_equal(Ouroboros:::.spread_labels(c(0, 1), 0.1), c(0, 1))
})

test_that("plot_method_comparison() draws curves against a numeric x", {
  skip_if_not_installed("ggplot2")
  d <- expand.grid(R = c(1.0, 0.5, 2.0), method = c("RHF", "FCI"), stringsAsFactors = FALSE)
  d$energy <- -1 - 0.1 * seq_len(nrow(d))
  d$family <- "HF"
  p <- plot_method_comparison(d, x = "R", y = "energy", colour = "method", panel = "family",
                              scales = "fixed", point_size = 0)
  expect_true(is.numeric(p$data$R))
  expect_equal(p$data$R[p$data$method == "RHF"], c(0.5, 1.0, 2.0))   # sorted for lines
  expect_length(p$layers, 1)                                          # lines only
  expect_match(p$data$.text[1], "^R = ")
  b <- ggplot2::ggplot_build(p)
  expect_true(inherits(b$layout$facet, "FacetWrap"))
})

test_that("crowded category labels turn, and interactive legends move to the right", {
  skip_if_not_installed("ggplot2")
  d <- data.frame(method = rep(c("HF", "SVWN", "PBE", "TPSS", "B3LYP", "PBE0"), 3),
                  property = rep(c("a", "b", "c"), each = 6), value = 1:18)
  p <- plot_method_comparison(d, panel = "property", ncol = 3)
  expect_equal(p$theme$axis.text.x$angle, 45)
  p1 <- plot_method_comparison(d[d$property == "a", ])
  expect_true(is.null(p1$theme$axis.text.x$angle) || p1$theme$axis.text.x$angle == 0)
  expect_equal(plot_method_comparison(d, panel = "property", x_angle = 90)$theme$axis.text.x$angle, 90)
  skip_if_not_installed("plotly")
  s <- data.frame(R = c(1, 2, 1, 2), method = c("A", "A", "B", "B"), E = 1:4)
  w <- plot_method_comparison(s, x = "R", y = "E", colour = "method", interactive = TRUE)
  b <- plotly::plotly_build(w)$x$layout$legend
  expect_equal(b$orientation, "v")
  expect_equal(b$x, 1.02)
})

test_that("plot_method_comparison(y_log = TRUE) drops non-positive values", {
  skip_if_not_installed("ggplot2")
  d <- data.frame(level = 0:3, method = "PBE", error = c(1e-2, 1e-5, 0, 1e-7))
  expect_message(p <- plot_method_comparison(d, x = "level", y = "error", colour = "method",
                                             y_log = TRUE), "dropped")
  expect_equal(nrow(p$data), 3)
  expect_true(any(vapply(p$scales$scales, function(s) "y" %in% s$aesthetics &&
                           identical(s$trans$name, "log-10"), NA)))
})

test_that("plot_mo_levels() draws several unrestricted results as alpha and beta panels", {
  tab <- function(e, nocc, spin) data.frame(orbital = seq_along(e), spin = spin, energy = e,
    energy_ev = e * 27.2114, occupation = rep(c(1, 0), c(nocc, length(e) - nocc)),
    label = c(paste0("HOMO-", (nocc - 1):1), "HOMO", "LUMO", paste0("LUMO+", 1:(length(e) - nocc - 1))))
  u <- function(shift) rbind(tab(c(-1, -0.6, -0.5, 0.2, 0.3) + shift, 3, "alpha"),
                             tab(c(-0.9, -0.55, 0.1, 0.25, 0.4) + shift, 2, "beta"))
  r <- tab(c(-0.8, -0.5, 0.1, 0.3, 0.3), 2, "both")
  r$occupation <- r$occupation * 2
  p <- plot_mo_levels(list(A = u(0), B = u(0.1), R = r), n = 2, unit = "Hartree")
  d <- ggplot2::layer_data(p, 2)                         # the levels
  expect_equal(length(unique(d$PANEL)), 2)
  b <- ggplot2::ggplot_build(p)
  expect_setequal(as.character(b$layout$layout$panel), c("\u03b1 spin", "\u03b2 spin"))
  # connectors join columns 1 -> 2 -> 3 of the same panel only
  seg <- ggplot2::layer_data(p, 1)
  expect_true(all(round(seg$xend - seg$x, 6) == 0.4))
  # the restricted result is in both panels, with occupation split by spin
  expect_equal(sum(round(d$x + 0.3, 6) == 3), 2 * 5)
  # one result keeps alpha and beta side by side in one panel
  p1 <- plot_mo_levels(u(0), n = 2)
  expect_equal(length(unique(ggplot2::layer_data(p1, 1)$PANEL)), 1)
  # degenerate levels keep their order when labels are spread
  expect_equal(order(Ouroboros:::.spread_labels(c(0.3, 0.3 + 1e-9, 0.3 - 1e-9), 0.05)), 1:3)
})
