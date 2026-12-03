test_that("package loads and NGLVieweR is available", {
  expect_true("Ouroboros" %in% loadedNamespaces())
  expect_true(is.function(NGLVieweR::NGLVieweR))
})
