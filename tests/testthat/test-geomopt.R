# geomopt_trajectory(solver = ) and plot_geomopt_history()

test_that("plot_geomopt_history() draws energy and gradient", {
  skip_if_not_installed("ggplot2")
  run <- list(energy = c(-76.0, -76.05, -76.0577, -76.05777),
              gradient = c(0.2, 0.05, 0.004, 0.0002))
  p <- plot_geomopt_history(list(a = run, b = run))
  expect_s3_class(p, "ggplot")
  expect_setequal(unique(p$data$run), c("a", "b"))
  expect_equal(nrow(p$data), 16)
  skip_if_not_installed("plotly")
  expect_s3_class(plot_geomopt_history(run, interactive = TRUE), "plotly")
})

test_that("geomeTRIC and PyBerny reach the same water minimum", {
  skip_if_no_pyscf()
  skip_if_not(isTRUE(reticulate::py_module_available("geometric")), "geomeTRIC missing")
  skip_if_not(isTRUE(reticulate::py_module_available("berny")), "PyBerny missing")
  start <- "O 0 0 0; H 1.10 0 0; H -0.3 0.95 0"
  runs <- lapply(c("geomeTRIC", "berny"), function(s) {
    mf <- RPySCF::scf_RHF(RPySCF::gto_M(atom = start, basis = "sto-3g", verbose = 0))
    geomopt_trajectory(mf, solver = s)
  })
  for (r in runs) {
    expect_gt(length(r$energy), 2)
    expect_equal(length(r$gradient), length(r$energy))
    expect_lt(tail(r$gradient, 1), 2e-3)
  }
  expect_equal(runs[[1]]$solver, "geomeTRIC")
  expect_equal(runs[[2]]$solver, "berny")
  expect_equal(tail(runs[[1]]$energy, 1), tail(runs[[2]]$energy, 1), tolerance = 1e-6)
})

test_that("geomopt_trajectory(grid_response = TRUE) converges SCAN and reports convergence", {
  skip_if_no_pyscf()
  skip_if_not(reticulate::py_module_available("geometric"), "geomeTRIC not available")
  mol <- RPySCF::pyscf_M(atom = "O 0 0 0; H 0 0.79 -0.57; H 0 -0.79 -0.57",
                         basis = "6-31g", verbose = 0L)
  ks <- RPySCF::dft_RKS(mol)
  ks$xc <- "scan"
  ks$grids$level <- 3L
  run <- geomopt_trajectory(ks, maxsteps = 30, grid_response = TRUE)
  expect_true(run$converged)
  expect_lt(tail(run$gradient, 1), 1e-3)
  hf <- RPySCF::scf_RHF(mol)
  expect_error(geomopt_trajectory(hf, grid_response = TRUE), "Kohn-Sham")
  expect_warning(r2 <- geomopt_trajectory(RPySCF::scf_RHF(mol), maxsteps = 1), "did not converge")
  expect_false(r2$converged)
})

test_that("plot_geomopt_history(reference = 'each') uses each run's own minimum", {
  skip_if_not_installed("ggplot2")
  a <- list(energy = c(-76.0, -76.05, -76.06), gradient = c(0.1, 0.01, 1e-4))
  b <- list(energy = c(-76.3, -76.36, -76.37), gradient = c(0.1, 0.01, 1e-4))
  p_c <- plot_geomopt_history(list(a = a, b = b))
  p_e <- plot_geomopt_history(list(a = a, b = b), reference = "each")
  ea <- function(p, run) p$data$value[p$data$run == run & grepl("^E", p$data$quantity)]
  expect_equal(ea(p_e, "a"), c(0.06, 0.01, 1e-10), tolerance = 1e-8)
  expect_equal(ea(p_e, "b"), c(0.07, 0.01, 1e-10), tolerance = 1e-8)
  expect_equal(ea(p_c, "a")[1], 0.37, tolerance = 1e-8)
})
