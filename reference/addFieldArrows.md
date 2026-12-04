# Add electric-field arrows

Draws the electric field at points (from
[`electric_field()`](https://akihav-utu.github.io/Ouroboros/reference/electric_field.md))
as arrows centred on the points, pointing along the field (the direction
of the force on a positive charge). The field strength varies by orders
of magnitude, so the arrow length grows with its square root, up to
`max_length` at `E_max`; the colour gives the strength on `colorScale`.
Each arrow is a cylinder and a cone, so the head size is set separately.
For a less busy picture see
[`field_lines()`](https://akihav-utu.github.io/Ouroboros/reference/field_lines.md)
and
[`addContours()`](https://akihav-utu.github.io/Ouroboros/reference/addContours.md).

## Usage

``` r
addFieldArrows(
  NGLVieweR,
  field,
  max_length = 0.9,
  E_max = NULL,
  colorScale = c("#FDE725", "#35B779", "#31688E", "#440154"),
  radius = 0.03,
  head_radius = 0.09,
  head_length = 0.25,
  name = "electric field"
)
```

## Arguments

- NGLVieweR:

  An NGLVieweR widget.

- field:

  Data frame from
  [`electric_field()`](https://akihav-utu.github.io/Ouroboros/reference/electric_field.md).

- max_length:

  Arrow length (Angstrom) at `E_max` and above.

- E_max:

  Field strength (a.u.) of the longest arrows and the top of the colour
  scale; default the 95th percentile of `field$E`.

- colorScale:

  Colours from weak to strong fields.

- radius:

  Shaft radius (Angstrom).

- head_radius, head_length:

  Size of the arrow heads (Angstrom); the head is at most 60 % of a
  short arrow.

- name:

  Name of the component.

## Value

The widget; `attr(widget, "E_max")` is the field strength of the longest
arrows.
