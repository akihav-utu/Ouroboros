#' NGLVieweR widgets for molecules
#'
#' `NGLVieweR_mole()` starts an [NGLVieweR::NGLVieweR()] widget from a
#' molecule; `addMole()` adds a molecule to an existing widget. Anything
#' [as_molecule()] accepts can be given: a PySCF `Mole` or SCF object, an
#' `ouroboros_molecule`, an SDF/XYZ/PDB/molden/cube file or text. The
#' molecule is sent to NGL as SDF text (bonds are guessed for PySCF molecules
#' and XYZ files, which have none). Ghost atoms are drawn with `ghost_param`
#' (by default faint). The result is an ordinary NGLVieweR widget, so all
#' NGLVieweR functions (`addRepresentation()`, `stageParameters()`,
#' `setSpin()`, ...) can be piped after it.
#'
#' Ouroboros sets NGL's near clipping distance (`clipDist`) to 0. NGL's
#' default of 10 Angstrom cuts away the front of small molecules when zoomed
#' in. Give `clipDist` in [NGLVieweR::stageParameters()] to override this.
#'
#' With `orient = TRUE` the view is turned to the principal axes of the
#' molecule: the direction of largest extent is horizontal, the next one
#' vertical, and the direction of smallest extent (the normal of a planar
#' molecule) points at the viewer. Only the view turns; coordinates are not
#' changed, so orbitals and densities added later stay in place. When
#' volumes are added, the zoom is fitted again once they are loaded, to the
#' molecule with a margin of 2.5 Angstrom.
#'
#' `rotate` turns the starting view further about the screen axes (degrees,
#' applied in the order x, y, z), e.g. `rotate = c(90, 0, 0)` to look at a
#' planar molecule edge-on, with its out-of-plane orbitals above and below.
#'
#' @param x A molecule (see above).
#' @param NGLVieweR An NGLVieweR widget.
#' @param representation NGL representation type, e.g. `"ball+stick"`,
#'   `"licorice"`, `"spacefill"`, `"line"`, or `NULL` for none.
#' @param param List of NGL representation parameters, e.g.
#'   `list(multipleBond = "symmetric", aspectRatio = 1.5)`.
#' @param ghost_param Parameters for ghost atoms, merged into `param`.
#' @param orient Turn the view to the principal axes of the molecule.
#' @param rotate `NULL`, or rotations of the starting view about the screen
#'   x, y and z axes in degrees, e.g. `c(90, 0, 0)`, applied after `view`.
#' @param view Starting orientation (with `orient = TRUE`).
#'   `"three-quarter"` (default) takes the principal axes of the atoms
#'   together with the isosurfaces visible at the start (each isosurface
#'   weighted like the whole molecule), puts the longest axis horizontally,
#'   and looks along the flattest direction tilted by `tilt` degrees about
#'   the horizontal screen axis, so that a planar molecule and lobes above
#'   and below its plane are both seen. `"face"` looks face-on at the
#'   molecule (along the flattest principal axis of the atoms; the earlier
#'   default), `"edge"` at its edge (along the middle axis). `"spread"`,
#'   for molecules without surfaces: the main axis vertical (the unique axis
#'   of a symmetric top, one bond of a spherical top, else the middle
#'   principal axis), seen from 20 degrees above, with the azimuth that
#'   maximises the smallest on-screen distance between two
#'   atoms, so that no atom hides another (e.g. the cyclohexane chair, SF6,
#'   ferrocene); planar and linear molecules, and views with surfaces, get
#'   the three-quarter view. The default can be changed with
#'   `options(Ouroboros.view = "face")`. A numeric `view` is a view of your
#'   own: a 3 x 3 orthonormal matrix whose columns are the directions (in the
#'   molecule's coordinates) shown along the screen x, y and z axes, or the
#'   16 numbers of the 4 x 4 matrix of a viewer's `x$ouroboros$view$basis`;
#'   it is used as given (turned further by `rotate`, `tilt` is ignored), and
#'   only the zoom is fitted.
#' @param tilt Tilt of the three-quarter view in degrees, or `"auto"`
#'   (default): 45 degrees when the molecule is flat along the viewing
#'   direction and the visible isosurfaces reach out on both sides of its
#'   plane (e.g. pi orbitals), so that the lobes underneath are seen too;
#'   25 degrees otherwise.
#' @param fill Fraction of the viewer (width or height, whichever limits)
#'   filled by the atoms and the visible isosurfaces at the start;
#'   default `getOption("Ouroboros.fill", 0.9)`.
#' @param width,height,elementId Passed to [NGLVieweR::NGLVieweR()].
#' @param material Material preset, e.g. `"glass"`, `"glossy"`, `"matte"`,
#'   `"metal"` (see [ngl_material()]), or a list of NGL parameters; `param`
#'   overrides it.
#' @return An NGLVieweR htmlwidget.
#' @seealso [addCube()], [addOrbital()], [addAtomValues()],
#'   [pubchem_molecule()].
#' @examples
#' water <- molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
#'                   c(0.1173, -0.4692, -0.4692))
#' if (interactive()) {
#'   NGLVieweR_mole(water) |>
#'     NGLVieweR::stageParameters(backgroundColor = "white")
#' }
#' @export
NGLVieweR_mole <- function(x, representation = "ball+stick", param = list(),
                           ghost_param = list(opacity = 0.3), orient = TRUE,
                           width = NULL, height = NULL, elementId = NULL,
                           material = "default", rotate = NULL,
                           view = getOption("Ouroboros.view", "three-quarter"),
                           tilt = "auto", fill = getOption("Ouroboros.fill", 0.9)) {
  m <- as_molecule(x)
  w <- NGLVieweR::NGLVieweR(write_sdf(m), format = "sdf", width = width,
                            height = height, elementId = elementId)
  w <- .with_hook(w)
  w <- .view_setup(w, m, orient, rotate, view, tilt, fill,
                   pad = .atom_radius(representation, param))
  # the atoms-only view, completed before rendering by .finalise_view()
  w <- .finalise_view(w)
  .mole_reps(w, m, representation, .with_material(param, material), ghost_param)
}

#' @rdname NGLVieweR_mole
#' @export
addMole <- function(NGLVieweR, x, representation = "ball+stick", param = list(),
                    ghost_param = list(opacity = 0.3), material = "default") {
  m <- as_molecule(x)
  w <- NGLVieweR::addStructure(.with_hook(NGLVieweR), write_sdf(m), format = "sdf")
  w <- .view_add_atoms(w, m)
  .mole_reps(w, m, representation, .with_material(param, material), ghost_param)
}

#' Add a cube volume as isosurfaces
#'
#' Adds a Gaussian cube (orbital, density, potential) to an NGLVieweR widget
#' and draws it as NGL `"surface"` representations at `isolevel` (an
#' absolute value, `isolevelType = "value"`). With `sign = "both"` (for
#' orbitals and difference densities) a second surface is drawn at
#' `-isolevel` with NGL's `negateIsolevel`. NGL converts the cube's Bohr
#' coordinates to Angstrom, so the surfaces match molecules added with
#' [NGLVieweR_mole()].
#'
#' The volume is loaded by the Ouroboros render hook, not as an NGLVieweR
#' structure, so it does not count in NGLVieweR's `structure` numbers, and
#' widgets with volumes also work in Shiny. The surfaces are NGL
#' representations named `name`, so they can be changed in Shiny with
#' `NGLVieweR::updateRepresentation(proxy, name, param = list(isolevel = ...))`
#' or `NGLVieweR::updateVisibility()`.
#'
#' @param NGLVieweR An NGLVieweR widget.
#' @param cube A cube file path, cube text, or an `ouroboros_cube`
#'   ([read_cube()]). For an `ouroboros_cube`, a warning is given when the
#'   isosurface reaches the edge of the grid (it would be cut off there).
#' @param isolevel Isosurface value (in the cube's units, e.g. Bohr^-3/2 for
#'   orbitals, e/Bohr^3 for densities).
#' @param sign `"both"`, `"positive"` or `"negative"` surfaces.
#' @param color Colours of the positive and negative surfaces (default blue
#'   and red, or the theme's).
#' @param opacity Surface opacity (0-1); default 0.6, or the material's.
#'   Given explicitly, it overrides the material.
#' @param name Name of the surface representations (both signs).
#' @param digits Significant digits when an `ouroboros_cube` is written for
#'   the viewer (fewer makes smaller widgets).
#' @param param Further NGL surface parameters, e.g.
#'   `list(wireframe = TRUE, smooth = 2)`; they override the defaults.
#' @param material Material of both surfaces (e.g. `"glass"`), or two
#'   (positive, negative), see [ngl_material()]; overrides the theme's.
#' @param theme Colours and materials of the two signs, e.g.
#'   `"cobalt_ruby"` (cobalt blue and ruby glass) or `"egyptian_turquoise"`
#'   (Egyptian gold and turquoise), see [surface_theme()].
#' @return The widget.
#' @seealso [addOrbital()], [addDensity()], [addMep()], [ngl_material()].
#' @export
addCube <- function(NGLVieweR, cube, isolevel = 0.05,
                    sign = c("both", "positive", "negative"),
                    color = c("blue", "red"), opacity = 0.6, name = "cube",
                    digits = 5, param = list(), material = NULL, theme = NULL) {
  sign <- match.arg(sign)
  if (missing(color)) color <- NULL
  if (missing(opacity)) opacity <- NULL
  .check_edge(cube, isolevel)
  reps <- .surface_reps(isolevel, sign, color, opacity, name, param, material, theme)
  w <- .view_add_object(NGLVieweR, name,
                        if (!is.null(NGLVieweR$ouroboros_view)) .cube_shell_points(cube, isolevel, sign))
  .add_action(w, list(type = "volume", name = name, ext = "cube",
                      data = .cube_text(cube, digits = digits),
                      representations = reps))
}

# NGL surface representations at +isolevel and/or -isolevel
# Surface representations of the positive and negative isosurfaces. NULL
# colour, opacity or material mean: from the theme, else the defaults (blue
# and red, opacity 0.6, NGL's default material); an explicit opacity
# overrides the material's.
.surface_reps <- function(isolevel, sign = "both", color = c("blue", "red"),
                          opacity = 0.6, name = "cube", param = list(),
                          material = NULL, theme = NULL) {
  th <- if (!is.null(theme)) surface_theme(theme)
  color <- rep_len(color %||% th$color %||% c("blue", "red"), 2)
  mats <- if (!is.null(material)) {
    m <- if (is.character(material) && length(material) == 2) as.list(material) else
      list(material, material)
    lapply(m, ngl_material)
  } else th$material %||% list(list(), list())
  one <- function(k, extra) {
    p <- utils::modifyList(list(isolevelType = "value", isolevel = abs(isolevel),
                                opacity = 0.6, name = name), mats[[k]])
    if (!is.null(opacity)) p$opacity <- opacity
    utils::modifyList(utils::modifyList(p, c(list(color = color[k]), extra)), param)
  }
  reps <- list()
  if (sign %in% c("both", "positive")) {
    reps <- c(reps, list(list(type = "surface", param = one(1, list()))))
  }
  if (sign %in% c("both", "negative")) {
    reps <- c(reps, list(list(type = "surface", param = one(2, list(negateIsolevel = TRUE)))))
  }
  reps
}

#' Add a molecular orbital or a density
#'
#' `addOrbital()` computes one orbital on a grid with
#' `pyscf.tools.cubegen.orbital` ([cubegen_orbital()]) and adds it as
#' positive and negative isosurfaces ([addCube()]). `addDensity()` does the
#' same for the total or spin density with `cubegen.density`. Both need
#' 'RPySCF'.
#'
#' @param NGLVieweR An NGLVieweR widget.
#' @param mf A converged PySCF mean-field object (`scf_RHF()`, `dft_UKS()`,
#'   ...), the result of [molden_load()], or a `Mole` together with
#'   `mo_coeff` (or `dm`).
#' @param orbital An orbital name (`"HOMO"`, `"LUMO+1"`, ...; see
#'   [orbital_index()]) or an R column number of `mo_coeff`.
#' @param spin `"alpha"` or `"beta"` orbitals of unrestricted results.
#' @param mo_coeff Orbital coefficients to use instead of `mf$mo_coeff`,
#'   e.g. localised orbitals; `orbital` must then be a column number.
#' @param dm Density matrix instead of `mf$make_rdm1()`.
#' @param type `"total"` or `"spin"` (alpha minus beta) density.
#' @param isolevel Isosurface value; `addDensity()` defaults to 0.02 for the
#'   total and 0.005 for the spin density.
#' @param color,opacity,name,param,material,theme See [addCube()]; `name`
#'   defaults to the orbital name (e.g. `"HOMO"`) or `"density"`.
#' @param nx,ny,nz,resolution,margin Grid, see [cubegen_orbital()]. The
#'   default 60 points per axis gives about 2.7 MB of cube text per surface.
#'   The margin (Bohr) is larger than PySCF's default of 3, which can cut off
#'   diffuse orbitals such as pi* at 0.05; a warning is given when the
#'   surface reaches the edge of the grid.
#' @param digits Significant digits of the grid values sent to the viewer.
#' @return The widget.
#' @examples
#' \dontrun{
#' library(RPySCF)
#' mol <- gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
#'              basis = "6-31G", verbose = 0)
#' mf <- scf_RHF(mol)
#' mf$kernel()
#' NGLVieweR_mole(mf) |> addOrbital(mf, "HOMO")
#' NGLVieweR_mole(mf) |> addDensity(mf, isolevel = 0.1)
#' }
#' @export
addOrbital <- function(NGLVieweR, mf, orbital = "HOMO", spin = c("alpha", "beta"),
                       mo_coeff = NULL, isolevel = 0.05, color = c("blue", "red"),
                       opacity = 0.6, name = NULL, nx = 60, ny = 60, nz = 60,
                       resolution = NULL, margin = 5, digits = 4,
                       param = list(), material = NULL, theme = NULL) {
  spin <- match.arg(spin)
  if (missing(color)) color <- NULL
  if (missing(opacity)) opacity <- NULL
  cube <- orbital_cube(mf, orbital, spin, mo_coeff, nx, ny, nz, resolution, margin)
  if (is.null(name)) name <- if (is.numeric(orbital)) paste("orbital", orbital) else orbital
  addCube(NGLVieweR, cube, isolevel = isolevel, sign = "both", color = color,
          opacity = opacity, name = name, digits = digits, param = param,
          material = material, theme = theme)
}

#' @rdname addOrbital
#' @export
addDensity <- function(NGLVieweR, mf, dm = NULL, type = c("total", "spin"),
                       isolevel = NULL, color = c("blue", "red"), opacity = 0.6,
                       name = "density", nx = 60, ny = 60, nz = 60,
                       resolution = NULL, margin = 4, digits = 4,
                       param = list(), material = NULL, theme = NULL) {
  type <- match.arg(type)
  if (missing(color)) color <- NULL
  if (missing(opacity)) opacity <- NULL
  mol <- .as_mole(mf)
  d <- .density_matrix(mf, dm, type)
  if (is.null(isolevel)) isolevel <- if (type == "total") 0.02 else 0.005
  cube <- .cube_tempfile(cubegen_density, mol, d, nx, ny, nz, resolution, margin)
  addCube(NGLVieweR, cube, isolevel = isolevel,
          sign = if (type == "total") "positive" else "both", color = color,
          opacity = opacity, name = name, digits = digits, param = param,
          material = material, theme = theme)
}

#' Orbital cube
#'
#' Computes one orbital on a grid with `pyscf.tools.cubegen.orbital` and
#' returns it as an `ouroboros_cube`, e.g. for [addCube()], [write_cube()] or
#' cube arithmetic. Arguments as in [addOrbital()].
#'
#' @inheritParams addOrbital
#' @return An `ouroboros_cube`.
#' @export
orbital_cube <- function(mf, orbital = "HOMO", spin = c("alpha", "beta"),
                         mo_coeff = NULL, nx = 60, ny = 60, nz = 60,
                         resolution = NULL, margin = 5) {
  spin <- match.arg(spin)
  if (.is_mole(mf)) {
    if (is.null(mo_coeff) || !is.numeric(orbital)) {
      stop("with a Mole, give 'mo_coeff' and a column number as 'orbital'.",
           call. = FALSE)
    }
  }
  mol <- .as_mole(mf)
  C <- if (is.null(mo_coeff)) .mo_coeff(mf, spin) else mo_coeff
  j <- if (is.numeric(orbital)) as.integer(orbital) else orbital_index(mf, orbital, spin)
  coeff <- if (is.null(dim(C))) as.numeric(C) else C[, j]
  .cube_tempfile(cubegen_orbital, mol, coeff, nx, ny, nz, resolution, margin)
}

#' Add the electrostatic potential on a density surface
#'
#' Computes the electron density and the molecular electrostatic potential
#' (`pyscf.tools.cubegen.density` and `.mep`) on the same grid and draws the
#' density isosurface at `isolevel`, coloured by the potential (NGL's
#' `colorScheme = "volume"`). With NGL's `"rwb"` scale, negative potential
#' (electron-rich regions) is red and positive potential blue. Needs 'RPySCF',
#' unless the two cubes are given (`density`, `potential`), e.g. from
#' [density_cube()] and [mep_cube()] or cube files of another program.
#'
#' The potential is in atomic units (Hartree per unit charge). By default
#' the colour domain is symmetric, `c(-m, m)`, where `m` is the 98th
#' percentile of `|potential|` on grid points near the surface.
#'
#' @inheritParams addDensity
#' @param isolevel Density of the surface in e/Bohr^3 (0.002 is close to the
#'   van der Waals surface).
#' @param domain Potential values at the ends of the colour scale.
#' @param colorScale A scale of [color_scale()] (`"rwb"`, the default, or
#'   `"gaussview"`), another NGL colour scale name, or a vector of colours
#'   from the most negative to the most positive potential.
#' @param margin Space around the molecule in Bohr; the 0.002 surface needs
#'   about 5.
#' @param opacity Surface opacity (0-1); the default (0.7, or the
#'   material's) lets the molecule show through.
#' @param name Name of the surface representation.
#' @param nx,ny,nz,resolution Grid, see [cubegen_orbital()].
#' @param param Further NGL surface parameters.
#' @param material Material preset of the surface, see [ngl_material()]; the
#'   colours come from the potential.
#' @param point_charges Instead of the molecule's own potential, colour the
#'   surface by the potential of these point charges (a data frame with `x`,
#'   `y`, `z` in Angstrom and `charge`, e.g. [protein_charges()]): for a
#'   ligand, the electrostatic potential the protein creates on its surface.
#'   Where it is positive (blue), the protein favours negative charge of the
#'   ligand, and vice versa.
#' @param density,potential Cubes ([read_cube()] objects or cube files) to
#'   use instead of computing them from `mf`: the surface is the `density`
#'   isosurface, coloured by `potential` on the same grid. Any pair of cubes
#'   on one grid works, e.g. a surface coloured by an index cube with a
#'   colour per value. With `density` and `point_charges`, the potential
#'   comes from the charges. `mf` may then be `NULL`.
#' @return The widget. The domain used is in `attr(widget, "mep_domain")`.
#' @export
addMep <- function(NGLVieweR, mf, dm = NULL, isolevel = 0.002, domain = NULL,
                   colorScale = "rwb", opacity = 0.7, name = "mep",
                   nx = 60, ny = 60, nz = 60, resolution = NULL, margin = 5,
                   digits = 4, param = list(), point_charges = NULL,
                   material = NULL, density = NULL, potential = NULL) {
  if (missing(opacity)) opacity <- NULL
  as_cube <- function(x) if (inherits(x, "ouroboros_cube")) x else read_cube(x)
  if (!is.null(density)) {
    rho <- as_cube(density)
    if (!is.null(potential)) {
      pot <- as_cube(potential)
      if (!identical(dim(pot$data), dim(rho$data)) ||
          max(abs(pot$origin - rho$origin)) > 1e-6 || max(abs(pot$axes - rho$axes)) > 1e-6) {
        stop("addMep: 'density' and 'potential' must be on the same grid.", call. = FALSE)
      }
    } else if (!is.null(point_charges)) {
      pot <- .point_potential(rho, point_charges)
    } else {
      stop("addMep: give 'potential' (or 'point_charges') with 'density'.", call. = FALSE)
    }
  } else {
    if (!is.null(potential)) stop("addMep: 'potential' needs 'density' too.", call. = FALSE)
    mol <- .as_mole(mf)
    d <- .density_matrix(mf, dm, "total")
    rho <- .cube_tempfile(cubegen_density, mol, d, nx, ny, nz, resolution, margin)
    pot <- if (is.null(point_charges)) {
      .cube_tempfile(cubegen_mep, mol, d, nx, ny, nz, resolution, margin)
    } else .point_potential(rho, point_charges)
  }
  .check_edge(rho, isolevel)
  if (is.null(domain)) domain <- mep_domain(rho, pot, isolevel)
  colorScale <- .resolve_scale(colorScale, "potential")
  NGLVieweR <- .view_add_object(NGLVieweR, name,
    if (!is.null(NGLVieweR$ouroboros_view)) .cube_shell_points(rho, isolevel, "positive"))
  w <- .add_action(NGLVieweR, list(
    type = "mep", name = name,
    density = .cube_text(rho, digits = digits),
    potential = .cube_text(pot, digits = digits),
    param = utils::modifyList(utils::modifyList(
      list(isolevelType = "value", isolevel = isolevel, opacity = 0.7, name = name,
           colorScale = colorScale, colorDomain = I(as.numeric(domain))),
      .with_material(list(), material, opacity)), param)))
  attr(w, "mep_domain") <- domain
  w
}

#' Colour domain for a potential on a density surface
#'
#' @param density,potential `ouroboros_cube`s on the same grid.
#' @param isolevel Density of the surface.
#' @param probs Quantile of `|potential|` near the surface.
#' @return `c(-m, m)`.
#' @export
mep_domain <- function(density, potential, isolevel = 0.002, probs = 0.98) {
  near <- abs(density$data - isolevel) < 0.25 * isolevel
  v <- potential$data[near]
  if (!length(v)) v <- potential$data
  m <- unname(stats::quantile(abs(v), probs))
  c(-m, m)
}

#' Colour atoms by values
#'
#' Colours the atoms of a molecule in the widget by one value per atom, such
#' as Mulliken charges ([atomic_charges()]) or spin populations
#' ([spin_populations()]), and optionally labels them with the values. The
#' colours are computed in R with `grDevices::colorRamp(palette)`, as in
#' [NGLVieweR::colorByValue()] (which colours whole residues), and applied
#' with a per-atom NGL colour scheme.
#'
#' @param NGLVieweR An NGLVieweR widget.
#' @param values One number per atom, in the order of the molecule.
#' @param structure Which NGLVieweR structure (molecule) to colour,
#'   counting from 1.
#' @param representation NGL representation for the coloured atoms.
#' @param palette Colours from the lowest to the highest value; the default
#'   gives red for negative and blue for positive charges.
#' @param domain Values at the ends of the palette; by default symmetric
#'   around 0, `c(-m, m)` with `m = max(abs(values))`.
#' @param labels Label the atoms with the values.
#' @param digits Decimal places of the labels.
#' @param hide Hide the structure's other representations.
#' @param na_color Colour for `NA` values.
#' @param param,label_param Further NGL parameters for the representation and
#'   for the labels. Labels are 0.5 Angstrom high by default
#'   (`list(radiusType = "size", radiusSize = 0.5)`); e.g.
#'   `label_param = list(radiusSize = 0.3, color = "grey20")`.
#' @return The widget.
#' @examples
#' \dontrun{
#' mf <- RPySCF::scf_RHF(RPySCF::gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692;
#'                                       H 0 -0.7572 -0.4692", verbose = 0))
#' mf$kernel()
#' NGLVieweR_mole(mf) |> addAtomValues(atomic_charges(mf))
#' }
#' @export
addAtomValues <- function(NGLVieweR, values, structure = 1,
                          representation = "ball+stick",
                          palette = c("red", "white", "blue"), domain = NULL,
                          labels = TRUE, digits = 2, hide = TRUE,
                          na_color = "grey", param = list(), label_param = list()) {
  structure <- .check_structure(NGLVieweR, structure)
  values <- as.numeric(values)
  n <- .structure_natm(NGLVieweR, structure)
  if (!is.na(n) && n != length(values)) {
    stop("structure ", structure, " has ", n, " atoms but ", length(values),
         " values were given.", call. = FALSE)
  }
  if (is.null(domain)) {
    m <- max(abs(values), na.rm = TRUE)
    domain <- if (m > 0) c(-m, m) else c(-1, 1)
  }
  pos <- (values - domain[1]) / (domain[2] - domain[1])
  pos <- pmin(pmax(pos, 0), 1)
  cols <- rep(.color_int(na_color), length(values))
  ok <- !is.na(pos)
  if (any(ok)) {
    rgb <- grDevices::colorRamp(palette)(pos[ok])
    cols[ok] <- as.integer(round(rgb[, 1]) * 65536 + round(rgb[, 2]) * 256 +
                             round(rgb[, 3]))
  }
  lab <- if (isTRUE(labels)) {
    ifelse(is.na(values), "NA", formatC(values, format = "f", digits = digits,
                                        flag = "+"))
  } else FALSE
  .add_action(NGLVieweR, list(
    type = "atomColors", structure = structure, representation = representation,
    param = param, colors = I(cols), naColor = .color_int(na_color),
    labels = if (isTRUE(labels)) I(lab) else FALSE, labelParam = label_param,
    hide = hide, palette = I(palette), domain = I(as.numeric(domain))))
}

# ---- internal helpers -------------------------------------------------------

.mole_reps <- function(w, m, representation, param, ghost_param) {
  if (is.null(representation)) return(w)
  g <- which(m$ghost) - 1L
  if (length(g) && is.null(param$sele)) {
    sele <- paste0("@", paste(g, collapse = ","))
    w <- NGLVieweR::addRepresentation(w, representation,
                                      param = c(param, list(sele = paste("not", sele))))
    return(NGLVieweR::addRepresentation(w, representation, param = utils::modifyList(
      c(param, list(sele = sele)), ghost_param)))
  }
  NGLVieweR::addRepresentation(w, representation, param = param)
}

.structure_natm <- function(w, structure) {
  s <- w$x$structures[[structure]]
  if (!identical(s$type, "file")) return(NA_integer_)
  m <- tryCatch(as_molecule(s$data, format = s$file_ext), error = function(e) NULL)
  if (is.null(m)) NA_integer_ else nrow(m)
}

.cube_tempfile <- function(fun, mol, x, nx, ny, nz, resolution, margin) {
  f <- tempfile(fileext = ".cube")
  on.exit(unlink(f))
  fun(mol, f, x, nx = nx, ny = ny, nz = nz, resolution = resolution,
      margin = margin)
  read_cube(f)
}

.density_matrix <- function(mf, dm, type) {
  if (is.null(dm)) {
    if (.is_mole(mf)) stop("with a Mole, give 'dm'.", call. = FALSE)
    dm <- .make_rdm1(mf)
  }
  if (length(dim(dm)) == 3) {
    return(if (type == "total") dm[1, , ] + dm[2, , ] else dm[1, , ] - dm[2, , ])
  }
  if (type == "spin") {
    stop("a spin density needs separate alpha and beta density matrices ",
         "(UHF, ROHF, UKS, ...).", call. = FALSE)
  }
  dm
}
