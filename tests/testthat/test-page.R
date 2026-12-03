# save_html_page(): a page that starts with a proper document type

test_that("a page is written with the doctype, the title and the widget", {
  w <- NGLVieweR_mole(water())
  d <- tempfile()
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  f <- file.path(d, "page.html")
  save_html_page(w, f, title = "a page", selfcontained = FALSE)
  txt <- readLines(f, warn = FALSE)
  expect_match(txt[1], "^<!DOCTYPE html>$")
  expect_true(any(grepl("document.title = \"a page\"", txt, fixed = TRUE)))
  expect_true(any(grepl("NGLVieweR", txt)))
  expect_true(dir.exists(file.path(dirname(f), "lib")))
})

test_that("the self-contained page keeps the doctype and embeds its scripts", {
  skip_if_not_installed("rmarkdown")
  skip_if(!nzchar(Sys.which("pandoc")) && !nzchar(Sys.getenv("RSTUDIO_PANDOC")),
          "pandoc not available")
  d <- tempfile()
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  f <- file.path(d, "page.html")
  save_html_page(htmltools::tagList(NGLVieweR_mole(water())), f, title = "water")
  txt <- readLines(f, warn = FALSE)
  expect_match(txt[1], "^<!DOCTYPE html>$")
  # the escaped declaration pandoc writes when the input is not stripped
  expect_false(any(grepl("&lt;!DOCTYPE", txt, fixed = TRUE)))
  expect_equal(sum(grepl("</head>", txt, fixed = TRUE)), 1)
  expect_false(any(grepl("</p>\\s*</head>", txt)))
  expect_false(dir.exists(file.path(dirname(f), "lib")))
})

test_that(".drop_doctype removes only the declaration", {
  r <- charToRaw("<!DOCTYPE html>\n<html>\nx\n")
  expect_identical(rawToChar(.drop_doctype(r)), "<html>\nx\n")
  expect_identical(rawToChar(.drop_doctype(charToRaw("<html>x"))), "<html>x")
})
