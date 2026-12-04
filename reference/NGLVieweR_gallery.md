# Several viewers as one gallery

Combines Ouroboros viewers (from
[`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md)
and the `add*()` functions, e.g.
`NGLVieweR_mole(mf) |> addMep(mf) |> addAtomValues(q)`) into one
interactive viewer with a grid of pictures below it. Every view is drawn
in turn in the same viewer and kept as a picture; clicking a picture
loads that view into the viewer, with its own orientation and zoom. A
page shows many 3D views this way with one viewer: browsers allow only
about 16 WebGL contexts per page and NGL uses up to 3 per viewer, so
more than about four separate viewers on a page can fail to render.

## Usage

``` r
NGLVieweR_gallery(
  views,
  titles = names(views),
  captions = NULL,
  ncol = min(3L, length(views)),
  start = 1,
  factor = 1,
  hint = NULL,
  labels = NULL,
  width = NULL,
  aspect = NULL
)
```

## Arguments

- views:

  A list of NGLVieweR widgets made with Ouroboros, best named (the names
  are the titles).

- titles, captions:

  Text above and below each picture (HTML allowed).

- ncol:

  Number of pictures per row.

- start:

  The view shown in the viewer at the start.

- factor:

  Resolution of the pictures relative to the viewer.

- hint:

  Text above the pictures once they are ready.

- labels:

  Text shown at the top of the viewer while a view is in it (HTML
  allowed; one per view), e.g. the name of the molecule. `NULL`: none.

- width:

  Width of the viewer (CSS, e.g. `"90%"`); `NULL` keeps the width of the
  first view (the htmlwidgets default is 960 px).

- aspect:

  Width-to-height ratio of the viewer. With a relative `width`, the
  height then follows the width when the page is resized. `NULL` keeps
  the height of the first view.

## Value

A browsable tag list: the viewer and the picture grid.

## Details

Each view keeps its structures, representations, surfaces, shapes
(dipole arrows, field lines), atom colours and labels, animations and
visibility toggles. Toggles act on components by name (`names =`);
toggles of structures (`structure =`) do not carry over. Stage settings
and controls are those of the first view.

## See also

[`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md),
[`addVisibilityToggle()`](https://akihav-utu.github.io/Ouroboros/reference/addVisibilityToggle.md).

## Examples

``` r
m <- molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
              c(0.1173, -0.4692, -0.4692))
views <- list(charges = NGLVieweR_mole(m) |> addAtomValues(c(-0.7, 0.35, 0.35)),
              dipole = NGLVieweR_mole(m) |> addDipole(c(0, 0, -1.9), origin = c(0, 0, 0)))
g <- NGLVieweR_gallery(views)
```
