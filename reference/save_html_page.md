# Save a viewer or a page of viewers as one HTML file

Writes a widget, a gallery or any `htmltools` tag list as a single HTML
file with every script, style and image embedded, so that it can be
opened or sent on its own.
[`htmlwidgets::saveWidget()`](https://rdrr.io/pkg/htmlwidgets/man/saveWidget.html)
does the same for one widget; this function also takes the tag lists
that galleries and
[`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md)
pages are made of.

## Usage

``` r
save_html_page(
  x,
  file,
  title = NULL,
  selfcontained = TRUE,
  background = "white"
)
```

## Arguments

- x:

  A widget, a gallery, or an `htmltools` tag list.

- file:

  Path of the HTML file to write.

- title:

  Title of the page (the browser tab); `NULL` leaves it.

- selfcontained:

  Embed everything in the one file (needs `pandoc`, through
  'rmarkdown'). With `FALSE` the scripts go in a `lib` directory next to
  the page.

- background:

  Background colour of the page.

## Value

The path, invisibly.

## Details

Two details of
[`rmarkdown::pandoc_self_contained_html()`](https://rdrr.io/pkg/rmarkdown/man/pandoc_self_contained_html.html),
which does the embedding, are handled here. It converts its input as
Markdown, where `<!DOCTYPE html>` is not a block of raw HTML, so the
declaration would end up escaped and shown as text at the top of the
page: it is removed before the conversion and written back afterwards.
And a `<title>` in the head makes the conversion take minutes, so
`title` is set with a small script instead.

## Examples

``` r
w <- NGLVieweR_mole(molecule(c("O", "H", "H"), c(0, 0.76, -0.76), c(0, 0.59, 0.59), 0))
f <- tempfile(fileext = ".html")
save_html_page(w, f, title = "water", selfcontained = FALSE)
unlink(f)
```
