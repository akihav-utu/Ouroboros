# Field lines in a plane

Evenly spaced field lines of the in-plane electric field \\E = -\nabla
V\\ of a plane map
([`mep_plane()`](https://akihav-utu.github.io/Ouroboros/reference/mep_plane.md)):
starting from seeds in order of decreasing field strength, each line is
traced forwards and backwards (second-order Runge-Kutta along the field
direction) until it reaches a masked region (`NA`), the edge of the map,
a weak field, or the neighbourhood of another line (Jobard and Lefer's
evenly spaced streamlines, simplified). Lines run in the direction of
the force on a positive charge, from positive towards negative
potential.

## Usage

``` r
field_lines(
  map,
  separation = 0.6,
  step = 0.05,
  max_length = 12,
  min_length = 0.8,
  E_min = 1e-04,
  stop_points = NULL,
  stop_radius = 0.25
)

addFieldLines(
  NGLVieweR,
  lines,
  color = "#222222",
  radius = 0.015,
  head_radius = 0.09,
  head_length = 0.28,
  arrow_spacing = 3,
  name = "field lines"
)
```

## Arguments

- map:

  An `ouroboros_plane` of the potential.

- separation:

  Distance between lines (Angstrom).

- step:

  Integration step (Angstrom).

- max_length, min_length:

  Longest and shortest line kept (Angstrom).

- E_min:

  Lines stop where the field is weaker (a.u.).

- stop_points:

  Points where lines end, e.g. the nuclei of the molecule (a molecule, a
  data frame with `x`, `y`, `z`, or a 3-column matrix; Angstrom): every
  nucleus is a source of the field, and without this a line traced
  backwards spirals around it.

- stop_radius:

  Distance from a stop point at which a line ends (Angstrom).

- NGLVieweR:

  An NGLVieweR widget.

- lines:

  Field lines from `field_lines()`.

- color:

  Line colour.

- radius:

  Line radius (Angstrom).

- head_radius, head_length:

  Arrow heads (Angstrom).

- arrow_spacing:

  Distance between arrow heads along a line (Angstrom); every line gets
  at least one, at its middle.

- name:

  Name of the component.

## Value

A list of data frames, one per line, with the points `x`, `y`, `z`
(Angstrom, in field direction), `u`, `v` and the field strength `E`
(a.u.).

## References

Jobard B, Lefer W (1997). Creating evenly-spaced streamlines of
arbitrary density. In: Visualization in Scientific Computing '97, 43-55.
[doi:10.1007/978-3-7091-6876-9_5](https://doi.org/10.1007/978-3-7091-6876-9_5)
