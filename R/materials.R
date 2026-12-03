#' Materials and surface themes
#'
#' `ngl_material()` returns NGL representation parameters that give a
#' material look; the `material` argument of [NGLVieweR_mole()],
#' [addMole()], [NGLVieweR_structure()], [addStructure()] and the surface
#' functions ([addCube()], [addOrbital()], [addDensity()], [addMep()],
#' [addExcitationDensity()]) uses them. NGL has no refraction or reflections,
#' so "glass" is a transparent, glossy surface, and "metal" a partly metallic
#' one (with NGL's lighting, full metalness looks dark).
#'
#' | Material | Parameters |
#' |---|---|
#' | `"default"` | none (NGL's defaults) |
#' | `"glass"` | opacity 0.35, roughness 0.05, metalness 0, no depth writing, front faces |
#' | `"tinted_glass"` | opacity 0.8, roughness 0.1, metalness 0, no depth writing, front faces (deep coloured glass with a crisp highlight; inner lobes show through) |
#' | `"glaze"` | opacity 0.75, roughness 0.1, metalness 0 (glassy but deep, like enamel) |
#' | `"mineral"` | opaque, roughness 0.4, metalness 0 (polished stone: a soft sheen, no glassy glint) |
#' | `"frosted"` | opacity 0.55, roughness 0.7, metalness 0, no depth writing, front faces |
#' | `"glossy"` | roughness 0.15, metalness 0 |
#' | `"matte"` | roughness 1, metalness 0 |
#' | `"metal"` | roughness 0.3, metalness 0.6 |
#' | `"polished_metal"` | opaque, roughness 0.12, metalness 0.35 (bright and shiny, but reads as a glaze) |
#' | `"gilded"` | opaque, roughness 0.6, metalness 0.65 (gold leaf: golden body darkening to the rim, wide warm highlight) |
#'
#' `surface_theme()` returns a colour and a material for each sign of a
#' two-sign surface (orbitals, spin and difference densities), used with the
#' `theme` argument of the surface functions. The cobalt, ruby, gold and
#' turquoise colours start from photographs (Iittala Kartio cobalt blue and
#' red glasses, polished gold, a turquoise cabochon), adjusted on screen: the
#' glass colours are a deep version of the default blue (hue 244 degrees, full
#' saturation, value 0.85) and a deep ruby red sampled from a photo (#AA0119, hue 352 degrees),
#' drawn as nearly opaque glass in which inner lobes still show; the gold is a metallic gold
#' leaf. The other themes take the colour pairs of the Ouroboros example
#' pages (ColorBrewer colours, NGL's default material):
#'
#' | Theme | Positive | Negative |
#' |---|---|---|
#' | `"default"` | blue | red |
#' | `"cobalt_ruby"` | cobalt blue, tinted glass (#0E00D9) | ruby red, tinted glass (#AA0119) |
#' | `"egyptian_turquoise"` | turquoise, mineral (#2F71A3) | Egyptian gold, gilded (#F5CB45) |
#' | `"egyptian_smalt"` | smalt, mineral (#001A99) | Egyptian gold, gilded |
#' | `"orange_turquoise"` | light blue (#67A9CF) | orange (#E66101) |
#' | `"red_green"` | green (#1B7837) | red (#B2182B) |
#' | `"green_orange"` | green (#1B9E77) | orange (#D95F02) |
#' | `"violet_yellow"` | violet (#7570B3) | yellow (#E6AB02) |
#' | `"red_lightblue"` | blue (#2166AC), opacity 0.85 | red (#B2182B), opacity 0.85 |
#' | `"green"` | green (#1B7837), opacity 0.5 | green (#1B7837), opacity 0.5 |
#'
#' `orange_turquoise` is the UHF H2 pair of the Hartree-Fock page (the beta
#' and alpha HOMOs), `green_orange` and `violet_yellow` the pi and pi*
#' orbitals of the post-Hartree-Fock page, and `red_green` the red of the
#' example pages with the green of `green`. `red_lightblue` is the colour pair
#' of the atomic, hybrid, water and benzene orbital galleries, and `green` is
#' for orbitals whose phase does not matter
#' or is mixed, such as the positive lobes of a whole hybrid set or a pair of
#' degenerate orbitals drawn together.
#'
#' Signs: the overall sign of an orbital is arbitrary, so all themes follow
#' one rule, the most common one in computed-orbital figures and software
#' (GaussView, Avogadro tutorials, WebMO: blue positive, red negative): the
#' colder colour is the positive one (blue, turquoise, smalt, green, violet).
#' It matches the potential colour scales, where blue is the higher value.
#' The names give the colours, not their order.
#'
#' Transparent surfaces show every layer behind them: a lobe's far wall and
#' other lobes blend their colours into the front one. The optional surface
#' parameter `frontOnly = TRUE` (in `param`, e.g. `addCube(..., param =
#' list(frontOnly = TRUE))`) draws only the nearest layer: the Ouroboros hook
#' adds an invisible copy of the surface that writes depth only, drawn after
#' the opaque atoms and sticks, so these stay visible. It is off by default.
#' Where two colours meet on one surface (a surface coloured by a volume),
#' the border follows the triangles of the surface mesh, i.e. the grid.
#'
#' A theme can also be given as a list in the same form as the return value
#' of `surface_theme()`, e.g. a modified one.
#'
#' Scene lighting is a stage setting, not a material: stronger direct light
#' and weaker ambient light make the highlights of glossy materials stand
#' out, e.g. `NGLVieweR::stageParameters(lightIntensity = 1.5,
#' ambientIntensity = 0.2)` (NGL's defaults are 1.2 and 0.3).
#'
#' @param name Material or theme name (see the tables).
#' @param ... Parameters that override the preset (e.g. `opacity = 0.5`).
#' @return `ngl_material()`: a list of NGL representation parameters.
#'   `surface_theme()`: a list with `color` (positive, negative) and
#'   `material` (a list of two parameter lists). `ngl_materials()` and
#'   `surface_themes()`: the available names.
#' @examples
#' ngl_material("glass")
#' ngl_material("glass", opacity = 0.5)
#' surface_theme("cobalt_ruby")
#' surface_themes()
#' NGLVieweR_mole(molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.76, -0.76),
#'                         c(0.12, -0.47, -0.47)), material = "glass")
#' \dontrun{
#' NGLVieweR_mole(mf) |> addOrbital(mf, "HOMO", theme = "cobalt_ruby")
#' NGLVieweR_mole(mf) |> addOrbital(mf, "LUMO", theme = "egyptian_turquoise") |>
#'   NGLVieweR::stageParameters(lightIntensity = 1.5, ambientIntensity = 0.2)
#' }
#' @export
ngl_material <- function(name = "default", ...) {
  if (is.list(name)) return(utils::modifyList(name, list(...)))
  name <- match.arg(name, names(.materials))
  utils::modifyList(.materials[[name]], list(...))
}

#' @rdname ngl_material
#' @export
ngl_materials <- function() names(.materials)

#' @rdname ngl_material
#' @export
surface_theme <- function(name = "default") {
  if (is.list(name)) {
    if (is.null(name$color) || length(name$color) != 2) {
      stop("surface_theme: a theme list needs 'color' (two colours) and 'material'.",
           call. = FALSE)
    }
    m <- name$material %||% "default"
    two <- (is.character(m) && length(m) == 2) || (is.list(m) && is.null(names(m)) &&
                                                    length(m) == 2)
    if (!two) m <- list(m, m)
    return(list(color = name$color, material = lapply(as.list(m), ngl_material)))
  }
  name <- match.arg(name, names(.themes))
  th <- .themes[[name]]
  list(color = th$color, material = lapply(th$material, ngl_material))
}

#' @rdname ngl_material
#' @export
surface_themes <- function() names(.themes)

.materials <- list(
  default = list(),
  glass = list(opacity = 0.35, roughness = 0.05, metalness = 0, depthWrite = FALSE,
               side = "front"),
  tinted_glass = list(opacity = 0.8, roughness = 0.1, metalness = 0, depthWrite = FALSE,
                      side = "front"),
  glaze = list(opacity = 0.75, roughness = 0.1, metalness = 0),
  mineral = list(opacity = 1, roughness = 0.4, metalness = 0),
  frosted = list(opacity = 0.55, roughness = 0.7, metalness = 0, depthWrite = FALSE,
                 side = "front"),
  glossy = list(roughness = 0.15, metalness = 0),
  matte = list(roughness = 1, metalness = 0),
  metal = list(roughness = 0.3, metalness = 0.6),
  polished_metal = list(opacity = 1, roughness = 0.12, metalness = 0.35),
  gilded = list(opacity = 1, roughness = 0.6, metalness = 0.65)
)

.themes <- list(
  default = list(color = c("blue", "red"), material = list("default", "default")),
  cobalt_ruby = list(color = c("#0E00D9", "#AA0119"),
                     material = list("tinted_glass", "tinted_glass")),
  egyptian_turquoise = list(color = c("#2F71A3", "#F5CB45"),
                            material = list("mineral", "gilded")),
  egyptian_smalt = list(color = c("#001A99", "#F5CB45"),
                        material = list("mineral", "gilded")),
  orange_turquoise = list(color = c("#67A9CF", "#E66101"), material = list("default", "default")),
  red_green = list(color = c("#1B7837", "#B2182B"), material = list("default", "default")),
  green_orange = list(color = c("#1B9E77", "#D95F02"), material = list("default", "default")),
  violet_yellow = list(color = c("#7570B3", "#E6AB02"), material = list("default", "default")),
  red_lightblue = list(color = c("#2166AC", "#B2182B"),
                       material = list(list(opacity = 0.85), list(opacity = 0.85))),
  green = list(color = c("#1B7837", "#1B7837"),
               material = list(list(opacity = 0.5), list(opacity = 0.5)))
)

#' Colour scales for potentials and densities
#'
#' Colours for surfaces and maps coloured by a value, from the lowest to the
#' highest value, for the `colorScale` of [addMep()] or the `palette` of
#' [addAtomValues()] and similar functions. Two conventions:
#'
#' * potentials (`quantity = "potential"`): red is negative (electron rich),
#'   blue positive (electron poor), as in GaussView and most MEP figures;
#' * densities (`quantity = "density"`, also density differences and spin
#'   densities): red is the higher value.
#'
#' | Scale | Potential, low to high | Density, low to high |
#' |---|---|---|
#' | `"rwb"` | red, white (0), blue | blue, white (0), red |
#' | `"gaussview"` | red, orange, yellow, green (0), turquoise, blue | blue, turquoise, green, yellow, orange, red |
#'
#' `"rwb"` is NGL's red-white-blue scale, the default of [addMep()] (e.g.
#' the MEP figure of the DFT example page). `"gaussview"` is the GaussView
#' (and Spartan) MEP rainbow, a hue sweep from red (0 degrees) to blue (240
#' degrees) at full saturation, given as nine colours 30 degrees apart. With
#' a symmetric domain, `c(-m, m)`, zero is white (`"rwb"`) or green
#' (`"gaussview"`); for a density, which is not negative, use `c(0, max)` to
#' span the whole scale. NGL interpolates between the colours in HCL space,
#' [grDevices::colorRamp()] in RGB; with these colours the two agree closely.
#'
#' @param name Scale name, see `color_scales()`.
#' @param quantity `"potential"` (red low) or `"density"` (red high).
#' @return `color_scale()`: a character vector of colours, lowest value
#'   first. `color_scales()`: the scale names.
#' @examples
#' color_scale()
#' color_scale("gaussview", "density")
#' \dontrun{
#' NGLVieweR_mole(mf) |> addMep(mf, colorScale = "gaussview")
#' }
#' @export
color_scale <- function(name = "rwb", quantity = c("potential", "density")) {
  name <- match.arg(name, names(.scales))
  quantity <- match.arg(quantity)
  cols <- .scales[[name]]
  if (quantity == "density") rev(cols) else cols
}

#' @rdname color_scale
#' @export
color_scales <- function() names(.scales)

# Potential order (red = negative); color_scale() reverses it for densities
.scales <- list(
  rwb = c("red", "white", "blue"),
  gaussview = grDevices::hsv(seq(0, 240, by = 30) / 360, 1, 1)
)

# A colorScale argument: a color_scales() name becomes its colours (NGL gets
# a vector); other NGL scale names and colour vectors pass through
.resolve_scale <- function(colorScale, quantity = "potential") {
  if (is.character(colorScale) && length(colorScale) == 1 &&
      colorScale %in% names(.scales)) {
    colorScale <- color_scale(colorScale, quantity)
  }
  if (length(colorScale) > 1) I(colorScale) else colorScale
}

# Representation parameters: material, then the explicit opacity (if any),
# then the user's param
.with_material <- function(param, material, opacity = NULL) {
  p <- ngl_material(material %||% "default")
  if (!is.null(opacity)) p$opacity <- opacity
  utils::modifyList(p, param)
}
