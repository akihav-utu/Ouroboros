# A gallery of a molecule library

Shows all molecules of a library (or some of them) in one interactive
viewer with a grid of pictures below it
([`NGLVieweR_gallery()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_gallery.md));
clicking a picture loads that molecule into the viewer. Each picture has
the title, the formula and point group, the `CAPTION` of the library,
and a "more" link that opens the `DESCRIPTION` in a floating box.

## Usage

``` r
NGLVieweR_library(
  library = NULL,
  names = NULL,
  category = NULL,
  representation = "ball+stick",
  param = list(),
  view = "spread",
  styles = c("ball+stick", "spacefill"),
  multiple_bonds = TRUE,
  intro = NULL,
  details = TRUE,
  ncol = 4,
  width = "90%",
  aspect = 960/500,
  ...
)
```

## Arguments

- library:

  A library from
  [`molecule_library()`](https://akihav-utu.github.io/Ouroboros/reference/molecule_library.md),
  a file, or the name of a library that comes with Ouroboros
  (`"molecules"`, `"biomolecules"`); `NULL` for the starter library.

- names, category:

  Molecules to show, by `NAME` or `CATEGORY` (`NULL`: all). The
  molecules are shown in library order.

- representation, param:

  Representation of the molecules, as in
  [`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md).

- view:

  Orientation, as in
  [`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md);
  `"spread"` (default) turns each molecule so that no atom hides
  another.

- styles:

  Drawing styles for a style button
  ([`addStyleToggle()`](https://akihav-utu.github.io/Ouroboros/reference/addStyleToggle.md)),
  the first one shown at the start; `NULL` for no button.

- multiple_bonds:

  Draw double and triple bonds, with a button to show or hide them
  ([`addBondOrderToggle()`](https://akihav-utu.github.io/Ouroboros/reference/addBondOrderToggle.md));
  `FALSE` for single sticks and no button.

- intro:

  A short introduction above the viewer (HTML). `NULL`: the introduction
  of a library that comes with Ouroboros, none for other libraries;
  `FALSE`: none.

- details:

  Show the formula and point group in the captions.

- ncol:

  Pictures per row.

- width, aspect:

  Width of the viewer (CSS; default 90 % of the page) and its
  width-to-height ratio, kept when the page is resized (default 960 /
  500, the htmlwidgets default size); see
  [`NGLVieweR_gallery()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_gallery.md).
  The name of the molecule shown, with its formula, is written at the
  top of the viewer.

- ...:

  Further arguments of
  [`NGLVieweR_gallery()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_gallery.md)
  (e.g. `start`, `factor`, `hint`).

## Value

A browsable tag list (the introduction, the viewer and the pictures),
for
[`save_html_page()`](https://akihav-utu.github.io/Ouroboros/reference/save_html_page.md)
or a Quarto/R Markdown page.

## See also

[`molecule_library()`](https://akihav-utu.github.io/Ouroboros/reference/molecule_library.md),
[`NGLVieweR_gallery()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_gallery.md).

## Examples

``` r
if (FALSE) { # \dontrun{
NGLVieweR_library()
NGLVieweR_library(category = "hydrocarbons and pi systems", representation = "licorice")
NGLVieweR_library("biomolecules", category = "nucleobases")
NGLVieweR_library(molecule_library("my_molecules.sdf"),
                  intro = "<h2>My molecules</h2><p>Molecules of my project.</p>")
save_html_page(NGLVieweR_library(), "molecules.html", title = "Molecule library")
} # }
```
