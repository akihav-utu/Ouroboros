# Add contour lines of a plane map

Draws contour lines (e.g. equipotential lines of
[`mep_plane()`](https://akihav-utu.github.io/Ouroboros/reference/mep_plane.md))
in 3D in their plane, computed with
[`grDevices::contourLines()`](https://rdrr.io/r/grDevices/contourLines.html),
as thin cylinders coloured by level: by default negative levels red
(electron rich) and positive blue, darker for larger values, zero grey.
Lines can carry their value as a label.

## Usage

``` r
addContours(
  NGLVieweR,
  map,
  levels,
  labels = TRUE,
  colorScale = c("#B2182B", "#EF8A62", "#999999", "#67A9CF", "#2166AC"),
  radius = 0.018,
  label_size = 0.4,
  label_color = NULL,
  min_label_length = 2,
  name = "contours"
)
```

## Arguments

- NGLVieweR:

  An NGLVieweR widget.

- map:

  An `ouroboros_plane`.

- levels:

  Contour levels (units of `map$value`).

- labels:

  Labels of the levels (same length as `levels`), `TRUE` for the values,
  or `FALSE`.

- colorScale:

  Colours from the most negative to the most positive level (the middle
  colour at zero).

- radius:

  Line radius (Angstrom).

- label_size, label_color:

  Text of the labels.

- min_label_length:

  Only lines at least this long (Angstrom) get a label.

- name:

  Name of the component.

## Value

The widget.
