# NGLVieweR widgets for molecules

`NGLVieweR_mole()` starts an
[`NGLVieweR::NGLVieweR()`](https://rdrr.io/pkg/NGLVieweR/man/NGLVieweR.html)
widget from a molecule; `addMole()` adds a molecule to an existing
widget. Anything
[`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
accepts can be given: a PySCF `Mole` or SCF object, an
`ouroboros_molecule`, an SDF/XYZ/PDB/molden/cube file or text. The
molecule is sent to NGL as SDF text (bonds are guessed for PySCF
molecules and XYZ files, which have none). Ghost atoms are drawn with
`ghost_param` (by default faint). The result is an ordinary NGLVieweR
widget, so all NGLVieweR functions (`addRepresentation()`,
`stageParameters()`, `setSpin()`, ...) can be piped after it.

## Usage

``` r
NGLVieweR_mole(
  x,
  representation = "ball+stick",
  param = list(),
  ghost_param = list(opacity = 0.3),
  orient = TRUE,
  width = NULL,
  height = NULL,
  elementId = NULL,
  material = "default",
  rotate = NULL,
  view = getOption("Ouroboros.view", "three-quarter"),
  tilt = "auto",
  fill = getOption("Ouroboros.fill", 0.9)
)

addMole(
  NGLVieweR,
  x,
  representation = "ball+stick",
  param = list(),
  ghost_param = list(opacity = 0.3),
  material = "default"
)
```

## Arguments

- x:

  A molecule (see above).

- representation:

  NGL representation type, e.g. `"ball+stick"`, `"licorice"`,
  `"spacefill"`, `"line"`, or `NULL` for none.

- param:

  List of NGL representation parameters, e.g.
  `list(multipleBond = "symmetric", aspectRatio = 1.5)`.

- ghost_param:

  Parameters for ghost atoms, merged into `param`.

- orient:

  Turn the view to the principal axes of the molecule.

- width, height, elementId:

  Passed to
  [`NGLVieweR::NGLVieweR()`](https://rdrr.io/pkg/NGLVieweR/man/NGLVieweR.html).

- material:

  Material preset, e.g. `"glass"`, `"glossy"`, `"matte"`, `"metal"` (see
  [`ngl_material()`](https://akihav-utu.github.io/Ouroboros/reference/ngl_material.md)),
  or a list of NGL parameters; `param` overrides it.

- rotate:

  `NULL`, or rotations of the starting view about the screen x, y and z
  axes in degrees, e.g. `c(90, 0, 0)`, applied after `view`.

- view:

  Starting orientation (with `orient = TRUE`). `"three-quarter"`
  (default) takes the principal axes of the atoms together with the
  isosurfaces visible at the start (each isosurface weighted like the
  whole molecule), puts the longest axis horizontally, and looks along
  the flattest direction tilted by `tilt` degrees about the horizontal
  screen axis, so that a planar molecule and lobes above and below its
  plane are both seen. `"face"` looks face-on at the molecule (along the
  flattest principal axis of the atoms; the earlier default), `"edge"`
  at its edge (along the middle axis). `"spread"`, for molecules without
  surfaces: the main axis vertical (the unique axis of a symmetric top,
  one bond of a spherical top, else the middle principal axis), seen
  from 20 degrees above, with the azimuth that maximises the smallest
  on-screen distance between two atoms, so that no atom hides another
  (e.g. the cyclohexane chair, SF6, ferrocene); planar and linear
  molecules, and views with surfaces, get the three-quarter view. The
  default can be changed with `options(Ouroboros.view = "face")`. A
  numeric `view` is a view of your own: a 3 x 3 orthonormal matrix whose
  columns are the directions (in the molecule's coordinates) shown along
  the screen x, y and z axes, or the 16 numbers of the 4 x 4 matrix of a
  viewer's `x$ouroboros$view$basis`; it is used as given (turned further
  by `rotate`, `tilt` is ignored), and only the zoom is fitted.

- tilt:

  Tilt of the three-quarter view in degrees, or `"auto"` (default): 45
  degrees when the molecule is flat along the viewing direction and the
  visible isosurfaces reach out on both sides of its plane (e.g. pi
  orbitals), so that the lobes underneath are seen too; 25 degrees
  otherwise.

- fill:

  Fraction of the viewer (width or height, whichever limits) filled by
  the atoms and the visible isosurfaces at the start; default
  `getOption("Ouroboros.fill", 0.9)`.

- NGLVieweR:

  An NGLVieweR widget.

## Value

An NGLVieweR htmlwidget.

## Details

Ouroboros sets NGL's near clipping distance (`clipDist`) to 0. NGL's
default of 10 Angstrom cuts away the front of small molecules when
zoomed in. Give `clipDist` in
[`NGLVieweR::stageParameters()`](https://rdrr.io/pkg/NGLVieweR/man/stageParameters.html)
to override this.

With `orient = TRUE` the view is turned to the principal axes of the
molecule: the direction of largest extent is horizontal, the next one
vertical, and the direction of smallest extent (the normal of a planar
molecule) points at the viewer. Only the view turns; coordinates are not
changed, so orbitals and densities added later stay in place. When
volumes are added, the zoom is fitted again once they are loaded, to the
molecule with a margin of 2.5 Angstrom.

`rotate` turns the starting view further about the screen axes (degrees,
applied in the order x, y, z), e.g. `rotate = c(90, 0, 0)` to look at a
planar molecule edge-on, with its out-of-plane orbitals above and below.

## See also

[`addCube()`](https://akihav-utu.github.io/Ouroboros/reference/addCube.md),
[`addOrbital()`](https://akihav-utu.github.io/Ouroboros/reference/addOrbital.md),
[`addAtomValues()`](https://akihav-utu.github.io/Ouroboros/reference/addAtomValues.md),
[`pubchem_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/pubchem_cids.md).

## Examples

``` r
water <- molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
                  c(0.1173, -0.4692, -0.4692))
if (interactive()) {
  NGLVieweR_mole(water) |>
    NGLVieweR::stageParameters(backgroundColor = "white")
}
```
