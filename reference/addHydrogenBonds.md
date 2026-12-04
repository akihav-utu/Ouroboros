# Add hydrogen bonds as dashed lines

Draws each hydrogen bond H...A as a thin line of alternating dashes
(default black on white, which stays visible on light and dark
surfaces), with the H...A distance as a label. The shapes are made with
[`addShape()`](https://akihav-utu.github.io/Ouroboros/reference/addShape.md).

## Usage

``` r
addHydrogenBonds(
  NGLVieweR,
  x,
  hbonds = NULL,
  ...,
  radius = 0.035,
  dash = 0.2,
  color = c("black", "white"),
  labels = TRUE,
  digits = 2,
  label_color = "black",
  label_size = 0.45,
  name = "hydrogen bonds"
)
```

## Arguments

- NGLVieweR:

  An NGLVieweR widget.

- x:

  The molecule shown in the widget (same coordinates).

- hbonds:

  Hydrogen bonds from
  [`hydrogen_bonds()`](https://akihav-utu.github.io/Ouroboros/reference/hydrogen_bonds.md);
  computed from `x` with the default criteria (and `...`) when `NULL`.

- ...:

  Passed to
  [`hydrogen_bonds()`](https://akihav-utu.github.io/Ouroboros/reference/hydrogen_bonds.md).

- radius:

  Radius of the line (Angstrom).

- dash:

  Length of one dash (Angstrom).

- color:

  Colours of the dashes and of the gaps between them.

- labels:

  Label each bond with its H...A distance.

- digits:

  Decimals of the distance labels.

- label_color, label_size:

  Colour and size (Angstrom) of the labels.

- name:

  Name of the component.

## Value

The widget. The hydrogen bonds drawn are in
`attr(widget, "hydrogen_bonds")`.
