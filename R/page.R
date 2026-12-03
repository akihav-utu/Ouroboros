#' Save a viewer or a page of viewers as one HTML file
#'
#' Writes a widget, a gallery or any `htmltools` tag list as a single HTML
#' file with every script, style and image embedded, so that it can be
#' opened or sent on its own. [htmlwidgets::saveWidget()] does the same for
#' one widget; this function also takes the tag lists that galleries and
#' [NGLVieweR_mole()] pages are made of.
#'
#' Two details of `rmarkdown::pandoc_self_contained_html()`, which does the
#' embedding, are handled here. It converts its input as Markdown, where
#' `<!DOCTYPE html>` is not a block of raw HTML, so the declaration would
#' end up escaped and shown as text at the top of the page: it is removed
#' before the conversion and written back afterwards. And a `<title>` in
#' the head makes the conversion take minutes, so `title` is set with a
#' small script instead.
#'
#' @param x A widget, a gallery, or an `htmltools` tag list.
#' @param file Path of the HTML file to write.
#' @param title Title of the page (the browser tab); `NULL` leaves it.
#' @param selfcontained Embed everything in the one file (needs `pandoc`,
#'   through 'rmarkdown'). With `FALSE` the scripts go in a `lib`
#'   directory next to the page.
#' @param background Background colour of the page.
#' @return The path, invisibly.
#' @examples
#' w <- NGLVieweR_mole(molecule(c("O", "H", "H"), c(0, 0.76, -0.76), c(0, 0.59, 0.59), 0))
#' f <- tempfile(fileext = ".html")
#' save_html_page(w, f, title = "water", selfcontained = FALSE)
#' unlink(f)
#' @export
save_html_page <- function(x, file, title = NULL, selfcontained = TRUE,
                           background = "white") {
  doc <- if (is.null(title)) x else htmltools::tagList(
    htmltools::tags$script(htmltools::HTML(sprintf(
      "document.title = %s;", jsonlite::toJSON(as.character(title)[1], auto_unbox = TRUE)))),
    x)
  if (!selfcontained) {
    htmltools::save_html(doc, file, background = background)
    return(invisible(file))
  }
  if (!requireNamespace("rmarkdown", quietly = TRUE)) {
    stop("a self-contained page needs the 'rmarkdown' package (and pandoc); ",
         "use selfcontained = FALSE instead.", call. = FALSE)
  }
  tmp <- tempfile(fileext = ".html")
  on.exit(unlink(tmp), add = TRUE)
  htmltools::save_html(doc, tmp, background = background)
  file <- file.path(normalizePath(dirname(file), mustWork = TRUE), basename(file))
  writeBin(.drop_doctype(readBin(tmp, "raw", file.size(tmp))), tmp)
  rmarkdown::pandoc_self_contained_html(tmp, file)
  writeBin(c(charToRaw("<!DOCTYPE html>\n"), readBin(file, "raw", file.size(file))), file)
  invisible(file)
}

# Removes the leading <!DOCTYPE ...> declaration (raw bytes, so that the
# encoding of the rest is untouched)
.drop_doctype <- function(raw) {
  head <- rawToChar(utils::head(raw, 200))
  Encoding(head) <- "bytes"
  m <- regexpr("<!DOCTYPE[^>]*>[\r\n]*", head, ignore.case = TRUE)
  if (m < 0) return(raw)
  keep <- seq_len(length(raw))
  raw[!(keep >= m & keep < m + attr(m, "match.length"))]
}
