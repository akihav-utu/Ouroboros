# Show point charges

Adds point charges (e.g.
[`protein_charges()`](https://akihav-utu.github.io/Ouroboros/reference/protein_charges.md))
to a widget as small spheres, coloured red (negative) to blue
(positive).

## Usage

``` r
addPointCharges(
  NGLVieweR,
  charges,
  min_charge = 0.3,
  radius = 0.3,
  domain = c(-0.8, 0.8),
  name = "point charges"
)
```

## Arguments

- NGLVieweR:

  An NGLVieweR widget.

- charges:

  A data frame with `x`, `y`, `z` (Angstrom) and `charge`.

- min_charge:

  Show only charges with at least this magnitude.

- radius:

  Sphere radius (Angstrom).

- domain:

  Charge range of the colour scale.

- name:

  Name of the NGL component.

## Value

The widget.
