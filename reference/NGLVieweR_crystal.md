# NGLVieweR widget for crystal structures

Shows a crystal from
[`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md)
or
[`cod_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md),
or a PySCF `Cell`
([`pyscf_cell()`](https://akihav-utu.github.io/Ouroboros/reference/pyscf_cell.md)),
with its unit cell (NGL's `"unitcell"` representation; the structure is
sent as PDB text with a CRYST1 record).

## Usage

``` r
NGLVieweR_crystal(
  x,
  representation = "ball+stick",
  param = list(),
  unitcell = TRUE,
  unitcell_param = list(),
  color = "auto",
  palette = .crystal_palette,
  boundary = TRUE,
  bond_orders = TRUE,
  highlight = NULL,
  highlight_param = list(),
  orient = TRUE,
  rotate = NULL,
  view = getOption("Ouroboros.view", "three-quarter"),
  tilt = "auto",
  fill = getOption("Ouroboros.fill", 0.9),
  width = NULL,
  height = NULL,
  elementId = NULL,
  material = "default"
)
```

## Arguments

- x:

  A crystal (an `ouroboros_molecule` with a `cell` attribute), a PySCF
  `Cell`, or a CIF file or text.

- representation:

  NGL representation of the atoms.

- param:

  NGL parameters of `representation`.

- unitcell:

  Draw the unit cell.

- unitcell_param:

  NGL parameters of the unit cell, e.g.
  `list(radiusSize = 0.08, colorValue = "black")`.

- color:

  Colour scheme (see above).

- palette:

  Colours used by `"molecule"`, `"sublattice"` and `"site"`.

- boundary:

  Show the images of atoms on the cell faces (networks).

- bond_orders:

  Show double and triple bonds in molecular crystals: bond orders are
  assigned per molecule with
  [`guess_bond_orders()`](https://akihav-utu.github.io/Ouroboros/reference/guess_bond_orders.md)
  (needs RDKit; skipped without it, for networks and for molecules RDKit
  cannot assign). `FALSE` draws single bonds only.

- highlight:

  Rows of atoms drawn as larger spheres (spacefill, covalent radii x
  0.9) over the representation. `NULL`: the dopants of
  [`dope_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/dope_crystal.md),
  if any.

- highlight_param:

  NGL parameters of the highlight representation.

- orient:

  Turn the view to the principal axes of the molecule.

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

- width, height, elementId:

  Passed to
  [`NGLVieweR::NGLVieweR()`](https://rdrr.io/pkg/NGLVieweR/man/NGLVieweR.html).

- material:

  Material preset, e.g. `"glass"`, `"glossy"`, `"matte"`, `"metal"` (see
  [`ngl_material()`](https://akihav-utu.github.io/Ouroboros/reference/ngl_material.md)),
  or a list of NGL parameters; `param` overrides it.

## Value

An NGLVieweR widget.

## Details

The view works as in
[`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md):
principal axes of the atoms, three-quarter tilt, and a zoom that fills
`fill` of the viewer with the atoms and the cell, centred on them. For a
supercell (`cells` in
[`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md))
the view is turned so that the unit cell (at the origin) is on the side
of the supercell nearer the viewer. NGL draws one unit cell, not the
supercell.

Colours (`color`):

- `"auto"` (default): `"molecule"` for molecular crystals,
  `"sublattice"` for networks of one element (graphite, diamond),
  `"element"` otherwise (quartz, salts).

- `"molecule"`: element colours, with the carbon colour alternating
  between symmetry-equivalent molecules of the cell (the same pattern in
  every cell; palette `palette`).

- `"sublattice"`: the two sublattices of a bipartite network (each bond
  joins the two), e.g. the A and B sites of the graphite layers or the
  two face-centred lattices of diamond; `"element"` if the network is
  not bipartite.

- `"site"`: one colour per crystallographic site (atom label).

- any NGL colour scheme, e.g. `"element"`, `"residueindex"`.

With `boundary = TRUE`, crystals without whole molecules (networks,
`expand = "cell"`) also show the periodic images of atoms on the faces,
edges and corners of the cell (or supercell), e.g. the 27 ions of the
familiar rock-salt cube. These are drawn only; the data are unchanged.

## See also

[`read_cif()`](https://akihav-utu.github.io/Ouroboros/reference/read_cif.md),
[`NGLVieweR_mole()`](https://akihav-utu.github.io/Ouroboros/reference/NGLVieweR_mole.md),
[`dope_crystal()`](https://akihav-utu.github.io/Ouroboros/reference/dope_crystal.md).

## Examples

``` r
if (FALSE) { # \dontrun{
f <- system.file("extdata", "cod", "1516479.cif", package = "Ouroboros")
NGLVieweR_crystal(read_cif(f))
NGLVieweR_crystal(read_cif(f, cells = c(2, 2, 1)), color = "element")
g <- system.file("extdata", "cod", "9011577.cif", package = "Ouroboros")
NGLVieweR_crystal(read_cif(g, expand = "cell", cells = c(3, 3, 2)))
} # }
```
