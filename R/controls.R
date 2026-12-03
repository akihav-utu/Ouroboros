#' Mouse and key controls of the viewers
#'
#' Ouroboros viewers ([NGLVieweR_mole()], [NGLVieweR_structure()] and the
#' widgets the `add*()` functions extend) change some of NGL's mouse and key
#' bindings; `setControls()` changes or turns off these changes.
#'
#' | Input | Action |
#' |---|---|
#' | left drag | rotate (free) |
#' | Alt + left drag | rotate about one axis only: a drag that starts mostly horizontally turns about the vertical axis, one that starts vertically about the horizontal axis (the axis is kept until the button is released) |
#' | right drag | rotate in the plane of the screen (NGL: translate) |
#' | Alt + right drag | rotate in the plane of the screen, about the axis nearest to the viewing direction |
#' | Ctrl + left drag | translate |
#' | scroll, Shift + left drag | zoom |
#' | middle drag | zoom and focus |
#' | `r` | reset: the starting orientation and zoom (NGL: re-centre only) |
#' | `i`, `k` | NGL: spin, rock |
#'
#' With `axes = "molecule"` (default) the locked rotations turn about the
#' molecule's own axes: the principal axes for [NGLVieweR_mole()] (the
#' viewer starts aligned to them), the x, y and z axes of the coordinates
#' otherwise; each drag uses the molecule axis closest to the screen axis.
#' With `axes = "screen"` they turn about the screen axes. At the start, and
#' after `r`, the two coincide.
#'
#' The keys work when the viewer has the focus (click it first). On macOS,
#' Alt is the Option key; Ctrl + click can act as a right click.
#'
#' @param NGLVieweR An NGLVieweR widget.
#' @param axis_lock Modifier key for the locked rotations: `"alt"`,
#'   `"shift"` or `"meta"`; `NULL` or `FALSE` turns them off. (`"ctrl"` is
#'   NGL's translation key.)
#' @param axes `"molecule"` or `"screen"`, see above.
#' @param plane_rotation Right drag rotates in the screen plane; `FALSE`
#'   keeps NGL's translation.
#' @param reset_key Key that resets the view; `NULL` or `FALSE` keeps NGL's
#'   `r` (re-centre).
#' @param enabled `FALSE` keeps all of NGL's default bindings.
#' @return The widget.
#' @examples
#' w <- NGLVieweR_mole(molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.76, -0.76),
#'                              c(0.12, -0.47, -0.47)))
#' setControls(w, axes = "screen")
#' setControls(w, axis_lock = "shift", reset_key = "0")
#' @export
setControls <- function(NGLVieweR, axis_lock = "alt", axes = c("molecule", "screen"),
                        plane_rotation = TRUE, reset_key = "r", enabled = TRUE) {
  axes <- match.arg(axes)
  off <- function(v) is.null(v) || isFALSE(v)
  if (!off(axis_lock)) {
    axis_lock <- match.arg(tolower(axis_lock), c("alt", "shift", "meta", "ctrl"))
    if (axis_lock == "ctrl") {
      warning("setControls: Ctrl + left drag is NGL's translation; it is replaced.",
              call. = FALSE)
    }
  }
  if (!off(reset_key) && (!is.character(reset_key) || nchar(reset_key) != 1)) {
    stop("setControls: 'reset_key' must be a single character.", call. = FALSE)
  }
  w <- .with_hook(NGLVieweR)
  w$x$ouroboros$controls <- list(
    enabled = isTRUE(enabled), axisLock = if (off(axis_lock)) FALSE else axis_lock,
    axes = axes, planeRotation = isTRUE(plane_rotation),
    resetKey = if (off(reset_key)) FALSE else reset_key)
  w
}

#' Add a button that swaps the colours of the two signs
#'
#' The overall sign of an orbital (or any two-sign surface) is arbitrary:
#' \eqn{\psi} and \eqn{-\psi} describe the same state. This button over the
#' viewer (top left) swaps the colours of the positive and negative surfaces
#' of the named components, so that a reader can choose which colour means
#' positive instead of having to assume it. The label shows the colour of the
#' positive surface ("Positive: blue" / "Positive: red"). In a gallery the
#' choice is kept when another picture is shown, and the button is shown only
#' on pictures that have such components.
#'
#' @param NGLVieweR An NGLVieweR widget.
#' @param names Names of the components (the `name` given to [addCube()],
#'   [addOrbital()], gallery components, ...).
#' @param colors The colours the surfaces were drawn with: positive, negative.
#' @param titles Words for the two colours on the button (default `colors`).
#' @param label Text before the colour on the button.
#' @return The widget.
#' @examples
#' w <- NGLVieweR_mole(molecule(c("O", "H", "H"), c(0, 0.76, -0.76), c(0, 0.59, 0.59), 0))
#' addSignToggle(w, names = "HOMO", titles = c("blue", "red"))
#' @export
addSignToggle <- function(NGLVieweR, names, colors = c("blue", "red"), titles = NULL,
                          label = "Positive") {
  if (length(colors) != 2) stop("'colors' needs two colours (positive, negative).", call. = FALSE)
  titles <- as.character(titles %||% colors)
  if (length(titles) != 2) stop("'titles' needs two words.", call. = FALSE)
  .add_action(NGLVieweR, list(type = "signcolors", label = as.character(label)[1],
                              names = I(as.character(names)), colors = I(as.character(colors)),
                              titles = I(titles)))
}

#' Add a button that shows or hides components
#'
#' Adds a button over the viewer (top left) that shows or hides structures
#' of the widget or components added by Ouroboros (by name), e.g. a
#' semi-transparent frame of reference such as a DNA backbone. In a gallery
#' the choice is kept when another picture is shown.
#'
#' @param NGLVieweR An NGLVieweR widget.
#' @param label Text on the button ("Hide DNA" / "Show DNA" for `"DNA"`).
#' @param structure Structures of the widget (1-based), e.g. `1` for the one
#'   given to [NGLVieweR_structure()].
#' @param names Names of components (the `name` given to [addCube()],
#'   [addShape()], gallery components, ...).
#' @param visible Shown at the start.
#' @return The widget.
#' @examples
#' w <- NGLVieweR_mole(molecule(c("O", "H", "H"), c(0, 0.76, -0.76), c(0, 0.59, 0.59), 0))
#' addVisibilityToggle(w, "water", structure = 1)
#' @export
addVisibilityToggle <- function(NGLVieweR, label, structure = NULL, names = NULL,
                                visible = TRUE) {
  if (is.null(structure) && is.null(names)) {
    stop("give 'structure' or 'names'.", call. = FALSE)
  }
  a <- list(type = "toggle", label = as.character(label)[1], visible = isTRUE(visible))
  if (!is.null(structure)) a$structure <- I(as.integer(structure))
  if (!is.null(names)) a$names <- I(as.character(names))
  .add_action(NGLVieweR, a)
}

#' Add a button that switches the colour scale of potential surfaces
#'
#' Adds a button to the bar over the viewer (top left, next to the buttons
#' of [addVisibilityToggle()]) that cycles the colour scale of the surfaces
#' coloured by a potential ([addMep()], MEP items of a gallery) through
#' `scales`, e.g. between NGL's red-white-blue and the GaussView rainbow.
#' The colour domain is kept. In a gallery the choice is kept when another
#' picture is shown; the still pictures keep the first scale.
#'
#' @param NGLVieweR An NGLVieweR widget.
#' @param scales Names of [color_scales()] (or a named list of colour
#'   vectors, lowest value first), shown in this order; the first is used at
#'   the start.
#' @param names Names of the components to recolour; `NULL` (default) means
#'   every surface coloured by a volume.
#' @param quantity `"potential"` (red = negative) or `"density"` (red =
#'   high), see [color_scale()].
#' @param label Text on the button before the scale name.
#' @return The widget.
#' @examples
#' w <- NGLVieweR_mole(molecule(c("O", "H", "H"), c(0, 0.76, -0.76), c(0, 0.59, 0.59), 0))
#' addColorScaleToggle(w)
#' @export
addColorScaleToggle <- function(NGLVieweR, scales = c("rwb", "gaussview"), names = NULL,
                                quantity = c("potential", "density"), label = "Colours") {
  quantity <- match.arg(quantity)
  if (is.character(scales)) {
    scales <- stats::setNames(lapply(scales, color_scale, quantity = quantity), scales)
  }
  if (!is.list(scales) || is.null(names(scales)) || any(!nzchar(names(scales))) ||
      length(scales) < 2) {
    stop("'scales' needs at least two named scales.", call. = FALSE)
  }
  a <- list(type = "colorscale", label = as.character(label)[1],
            scales = lapply(scales, function(v) I(as.character(v))),
            start = names(scales)[1])
  if (!is.null(names)) a$names <- I(as.character(names))
  .add_action(NGLVieweR, a)
}

#' A button that shows or hides multiple bonds
#'
#' Adds a button over the viewer that switches the drawing of double and
#' triple bonds (NGL's `multipleBond` of the ball+stick, licorice and line
#' representations) between `style` and single sticks. The bond orders come
#' from the structure (SDF, PubChem, [guess_bond_orders()]); bonds guessed
#' from distances are all single. In a gallery the state is kept from one
#' picture to the next.
#'
#' @inheritParams addVisibilityToggle
#' @param style `"symmetric"` (double bonds as two sticks side by side) or
#'   `"offset"` (a thinner second stick to one side).
#' @param visible Show the multiple bonds at the start.
#' @return The widget with the button.
#' @seealso [addVisibilityToggle()], [NGLVieweR_library()].
#' @examples
#' m <- molecule(c("C", "O"), c(0, 0), c(0, 0), c(0, 1.21),
#'               bonds = data.frame(from = 1, to = 2, order = 2))
#' NGLVieweR_mole(m) |> addBondOrderToggle()
#' @export
addBondOrderToggle <- function(NGLVieweR, label = "multiple bonds",
                               style = c("symmetric", "offset"), visible = TRUE) {
  style <- match.arg(style)
  .add_action(NGLVieweR, list(type = "bondorder", label = as.character(label)[1],
                              style = style, visible = isTRUE(visible)))
}

#' A button that switches between drawing styles
#'
#' Adds a button over the viewer that switches the molecules between
#' representations, e.g. ball+stick and spacefill. The other styles are
#' added to every structure as hidden representations; the button shows
#' the representations of one style and hides the others. The zoom follows
#' the style: the fit (`fill` of [NGLVieweR_mole()]) uses the radii that the
#' style draws (ball+stick 0.3 Angstrom, spacefill NGL's van der Waals
#' radii). In a gallery the style is kept from picture to picture. Call it
#' after the structures are added (e.g. after [addMole()]).
#'
#' @inheritParams addVisibilityToggle
#' @param styles NGL representation types; the first one is shown at the
#'   start and should be the representation the viewer was made with.
#' @param param Parameters of the added representations (a list, the same
#'   for all, e.g. `list(opacity = 0.8)`).
#' @return The widget with the button.
#' @seealso [addBondOrderToggle()], [NGLVieweR_library()].
#' @examples
#' m <- molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
#'               c(0.1173, -0.4692, -0.4692))
#' NGLVieweR_mole(m) |> addStyleToggle()
#' @export
addStyleToggle <- function(NGLVieweR, styles = c("ball+stick", "spacefill"), label = "style",
                           param = list()) {
  styles <- unique(as.character(styles))
  if (length(styles) < 2) stop("give at least two styles.", call. = FALSE)
  for (i in seq_along(NGLVieweR$x$structures)) {
    ar <- NGLVieweR$x$structures[[i]]$addRepresentation
    have <- unlist(ar$type)
    for (st in setdiff(styles, have)) {
      ar$type <- c(ar$type, list(st))
      ar$values <- c(ar$values, list(utils::modifyList(param, list(visible = FALSE))))
    }
    NGLVieweR$x$structures[[i]]$addRepresentation <- ar
  }
  if (!is.null(NGLVieweR$ouroboros_view)) NGLVieweR$ouroboros_view$styles <- styles
  .add_action(NGLVieweR, list(type = "style", label = as.character(label)[1],
                              styles = I(styles)))
}
