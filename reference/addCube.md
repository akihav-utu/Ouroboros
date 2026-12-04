# Add a cube volume as isosurfaces

Adds a Gaussian cube (orbital, density, potential) to an NGLVieweR
widget and draws it as NGL `"surface"` representations at `isolevel` (an
absolute value, `isolevelType = "value"`). With `sign = "both"` (for
orbitals and difference densities) a second surface is drawn at
`-isolevel` with NGL's `negateIsolevel`. NGL converts the cube's Bohr
coordinates to Angstrom, so the surfaces match molecules added with
[`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md).

## Usage

``` r
addCube(
  NGLVieweR,
  cube,
  isolevel = 0.05,
  sign = c("both", "positive", "negative"),
  color = c("blue", "red"),
  opacity = 0.6,
  name = "cube",
  digits = 5,
  param = list(),
  material = NULL,
  theme = NULL
)
```

## Arguments

- NGLVieweR:

  An NGLVieweR widget.

- cube:

  A cube file path, cube text, or an `ouroboros_cube`
  ([`read_cube()`](https://akihav-utu.github.io/Ouroboros/reference/read_cube.md)).
  For an `ouroboros_cube`, a warning is given when the isosurface
  reaches the edge of the grid (it would be cut off there).

- isolevel:

  Isosurface value (in the cube's units, e.g. Bohr^-3/2 for orbitals,
  e/Bohr^3 for densities).

- sign:

  `"both"`, `"positive"` or `"negative"` surfaces.

- color:

  Colours of the positive and negative surfaces (default blue and red,
  or the theme's).

- opacity:

  Surface opacity (0-1); default 0.6, or the material's. Given
  explicitly, it overrides the material.

- name:

  Name of the surface representations (both signs).

- digits:

  Significant digits when an `ouroboros_cube` is written for the viewer
  (fewer makes smaller widgets).

- param:

  Further NGL surface parameters, e.g.
  `list(wireframe = TRUE, smooth = 2)`; they override the defaults.

- material:

  Material of both surfaces (e.g. `"glass"`), or two (positive,
  negative), see
  [`ngl_material()`](https://akihav-utu.github.io/Ouroboros/reference/ngl_material.md);
  overrides the theme's.

- theme:

  Colours and materials of the two signs, e.g. `"cobalt_ruby"` (cobalt
  blue and ruby glass) or `"egyptian_turquoise"` (Egyptian gold and
  turquoise), see
  [`surface_theme()`](https://akihav-utu.github.io/Ouroboros/reference/ngl_material.md).

## Value

The widget.

## Details

The volume is loaded by the Ouroboros render hook, not as an NGLVieweR
structure, so it does not count in NGLVieweR's `structure` numbers, and
widgets with volumes also work in Shiny. The surfaces are NGL
representations named `name`, so they can be changed in Shiny with
`NGLVieweR::updateRepresentation(proxy, name, param = list(isolevel = ...))`
or
[`NGLVieweR::updateVisibility()`](https://rdrr.io/pkg/NGLVieweR/man/updateVisibility.html).

## See also

[`addOrbital()`](https://akihav-utu.github.io/Ouroboros/reference/addOrbital.md),
[`addDensity()`](https://akihav-utu.github.io/Ouroboros/reference/addOrbital.md),
[`addMep()`](https://akihav-utu.github.io/Ouroboros/reference/addMep.md),
[`ngl_material()`](https://akihav-utu.github.io/Ouroboros/reference/ngl_material.md).
