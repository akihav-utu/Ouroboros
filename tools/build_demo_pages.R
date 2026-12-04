# Renders the package demos (demo/) as standalone HTML pages for the pkgdown
# site, where the article "Demos" (vignettes/articles/demos.Rmd) links to them.
#
#   Rscript tools/build_demo_pages.R <out_dir> [demo ...]
#
# Without demo names, every demo listed in demo/00Index is run. Run it from the
# package source directory after the package is installed; <out_dir> is
# normally docs/demos (after pkgdown::build_site(), which does not remove it).
# Each demo runs in its own R session, non-interactively (no browser), and the
# pages and files it writes to tempdir() are copied to <out_dir>. Demos marked
# (RPySCF) in demo/00Index need RPySCF and PySCF; benzene_modes is the slowest
# (geometry optimisation and Hessian, a few minutes).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) stop("usage: Rscript tools/build_demo_pages.R <out_dir> [demo ...]")
out <- args[1]
demos <- args[-1]
if (!length(demos)) {
  index <- readLines(file.path("demo", "00Index"))
  demos <- sub("\\s.*$", "", index[nzchar(index)])
}
dir.create(out, recursive = TRUE, showWarnings = FALSE)
rscript <- file.path(R.home("bin"), "Rscript")

run_one <- function(d) {
  code <- sprintf(paste(
    "before <- list.files(tempdir());",
    "suppressMessages(demo(%s, package = 'Ouroboros', ask = FALSE, echo = FALSE));",
    "new <- setdiff(list.files(tempdir(), pattern = '[.](html|png|csv)$'), before);",
    "ok <- file.copy(file.path(tempdir(), new), %s, overwrite = TRUE);",
    "cat(sprintf('\\ndemo file: %%s\\n', new[ok]), sep = '')"),
    deparse(d), deparse(normalizePath(out)))
  t0 <- Sys.time()
  res <- system2(rscript, c("-e", shQuote(code)), stdout = TRUE, stderr = TRUE)
  status <- attr(res, "status")
  files <- sub("^demo file: ", "", grep("^demo file: ", res, value = TRUE))
  cat(sprintf("%-22s %5.0f s  %s\n", d, as.numeric(difftime(Sys.time(), t0, units = "secs")),
              if (is.null(status) || status == 0L) paste(files, collapse = ", ")
              else paste("FAILED:", paste(utils::tail(res, 5), collapse = "\n"))))
  files
}
invisible(lapply(demos, run_one))
