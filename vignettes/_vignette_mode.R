# Shared set-up of the Quarto vignettes in this folder.
#
# The full pages run quantum-chemistry calculations with RPySCF (PySCF) and
# take minutes to render; they are built for the package website. In the
# installed package the vignettes show the text and the code only: chunks
# are not run, inline values are left out, and each table and figure is
# replaced by a link to the same table or figure on the website.
#
# The full page is rendered when RPySCF is available and either the
# website is being built (pkgdown sets IN_PKGDOWN) or the environment
# variable OUROBOROS_FULL_VIGNETTES is "true".
full_vignette <- requireNamespace("RPySCF", quietly = TRUE) &&
  (nzchar(Sys.getenv("IN_PKGDOWN")) ||
     identical(Sys.getenv("OUROBOROS_FULL_VIGNETTES"), "true"))

if (!full_vignette) local({
  url <- tryCatch(utils::packageDescription("Ouroboros")$URL,
                  error = function(e) NULL)
  url <- if (is.character(url)) trimws(strsplit(url, ",")[[1]]) else character()
  site <- grep("github\\.io|r-universe\\.dev", url, value = TRUE)
  page <- paste0(tools::file_path_sans_ext(basename(knitr::current_input())), ".html")
  # appended to the captions of figures and tables
  link <- function(label) {
    if (!length(site)) return(" (shown on the package website)")
    sprintf(" ([shown on the package website](%s/articles/%s#%s))",
            sub("/$", "", site[1]), page, label)
  }
  svg <- "_vignette_placeholder.svg"   # stands in for figures and viewers
  knitr::knit_hooks$set(evaluate.inline = function(code, envir) "\u2026")
  assign(".vignette_site", site, envir = globalenv())
  knitr::opts_hooks$set(eval = function(options) {
    lab <- options$label
    if (startsWith(lab, "vignette-")) return(options)  # the chunks of this set-up
    if (!isTRUE(options$include)) { options$eval <- FALSE; return(options) }
    options$cache <- FALSE
    if (startsWith(lab, "fig-") && length(options$fig.cap)) {
      options$shown_code <- options$code
      options$code <- sprintf('knitr::include_graphics("%s")', svg)
      options$fig.cap <- paste0(options$fig.cap, link(lab))
      options$eval <- TRUE
    } else if (startsWith(lab, "tbl-") && length(options[["tbl-cap"]])) {
      options$shown_code <- options$code
      options$code <- 'knitr::kable(data.frame(x = "Table on the package website"), col.names = "")'
      options[["tbl-cap"]] <- paste0(options[["tbl-cap"]], link(lab))
      options$eval <- TRUE
    } else options$eval <- FALSE
    options
  })
  old_source <- knitr::knit_hooks$get("source")
  knitr::knit_hooks$set(source = function(x, options) {
    if (!is.null(options$shown_code)) x <- options$shown_code
    old_source(x, options)
  })
})

# Sentence at the top of the text-and-code version of a page
vignette_note <- function() {
  if (full_vignette) return(invisible())
  site <- get0(".vignette_site", envir = globalenv(), ifnotfound = character())
  page <- paste0(tools::file_path_sans_ext(basename(knitr::current_input())), ".html")
  where <- if (length(site))
    sprintf("[on the package website](%s/articles/%s)", sub("/$", "", site[1]), page)
  else "on the package website"
  cat("::: {.callout-note}\n",
      "This copy of the page shows the text and the R code. The calculations\n",
      "need 'RPySCF' (with PySCF) and take minutes, so they are not run here;\n",
      "the page with all results, tables and interactive figures is ", where, ".\n",
      ":::\n", sep = "")
}
