# Add shapes: cylinders, arrows, spheres and text

Draws geometric primitives with NGL's `Shape` class (`addCylinder()`,
`addArrow()`, `addSphere()`, `addText()`), for example measurements,
vectors or markers. The shapes are added by the Ouroboros render hook as
one component with a `"buffer"` representation.

## Usage

``` r
addShape(
  NGLVieweR,
  cylinders = NULL,
  arrows = NULL,
  spheres = NULL,
  texts = NULL,
  cones = NULL,
  name = "shape",
  param = list()
)
```

## Arguments

- NGLVieweR:

  An NGLVieweR widget.

- cylinders, arrows, cones:

  Data frames with the end points `x1`, `y1`, `z1`, `x2`, `y2`, `z2`
  (Angstrom), and optionally `color` and `radius`. Arrows and cones
  point from end 1 to end 2 (a cone's base is at end 1; NGL's arrows
  have a head of 1.5 times the shaft radius, so for larger heads draw a
  cylinder and a cone, as
  [`addFieldArrows()`](https://akihav-utu.github.io/Ouroboros/reference/addFieldArrows.md)
  does).

- spheres:

  Data frame with `x`, `y`, `z`, and optionally `color` and `radius`.

- texts:

  Data frame with `x`, `y`, `z`, `text`, and optionally `color` and
  `size` (Angstrom).

- name:

  Name of the component.

- param:

  Parameters of the `"buffer"` representation (e.g. `opacity`).

## Value

The widget.

## Examples

``` r
w <- NGLVieweR_mole(molecule(c("O", "H", "H"), c(0, 0.76, -0.76), c(0, 0.59, 0.59), 0))
w <- addShape(w, arrows = data.frame(x1 = 0, y1 = 0, z1 = 0, x2 = 0, y2 = 1.5, z2 = 0,
                                     color = "orange", radius = 0.05),
              texts = data.frame(x = 0, y = 1.8, z = 0, text = "dipole"))
```
