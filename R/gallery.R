# Galleries: several views (e.g. orbitals) as pictures in a grid, with one
# interactive viewer. NGLVieweR_gallery() combines ordinary Ouroboros
# viewers; the internal helpers below (.gallery() and its components) are
# used by normal_mode_gallery(). The demos in tools/ use NGLVieweR_gallery().
#
# All items are drawn in the same NGL viewer, one after the other, and saved
# as pictures (stage.makeImage()). Browsers allow only about 16 WebGL
# contexts per page and NGL uses up to 3 per viewer, so a grid of separate
# viewers stops rendering beyond a handful of panels.

.gallery_counter <- local({
  n <- 0L
  function() {
    n <<- n + 1L
    n
  }
})

# A gallery item: title and caption (HTML), components (from
# .gallery_volume() / .gallery_molecule() / .gallery_mep() / a .shape()),
# an optional view basis, and optionally the name of the component to
# zoom on (default: the whole stage).
.gallery_item <- function(title, components, caption = "", basis = NULL, focus = NULL) {
  item <- list(title = title, caption = caption, components = components)
  if (!is.null(basis)) item$basis <- I(as.numeric(basis))
  if (!is.null(focus)) item$focus <- focus
  item
}

# A cube as a gallery component, with surfaces as in addCube()
.gallery_volume <- function(cube, isolevel = 0.05, sign = "both",
                            color = c("blue", "red"), opacity = 0.6,
                            name = "volume", digits = 3, param = list(),
                            material = NULL, theme = NULL) {
  if (missing(color)) color <- NULL
  if (missing(opacity)) opacity <- NULL
  .check_edge(cube, isolevel)
  list(data = .cube_text(cube, digits = digits), ext = "cube", name = name,
       representations = .surface_reps(isolevel, sign, color, opacity, name, param,
                                        material, theme),
       view_points = .cube_shell_points(cube, isolevel, sign))
}

# A molecule as a gallery component; reps is a list of list(type, param)
.gallery_molecule <- function(x, reps = list(list(type = "ball+stick", param = list())),
                              name = "molecule") {
  m <- as_molecule(x)
  list(data = write_sdf(m), ext = "sdf", name = name, representations = reps,
       view_atoms = as.matrix(m[c("x", "y", "z")]))
}

# An animation (normal mode, optimisation, ...) as a gallery component: the
# frames are loaded as an NGL trajectory and played when the item is shown
# (not while the still pictures are being made). Arguments as addTrajectory().
.gallery_trajectory <- function(frames, representation = "ball+stick", param = list(),
                                timeout = 50, step = 1, interpolateType = "",
                                interpolateStep = 5, mode = "loop", direction = "forward",
                                name = "trajectory") {
  frames <- .as_frames(frames)
  list(data = write_pdb(frames), ext = "pdb", name = name, asTrajectory = TRUE,
       representations = list(list(type = representation, param = param)),
       player = list(step = as.integer(step), timeout = timeout,
                     interpolateType = interpolateType,
                     interpolateStep = as.integer(interpolateStep), mode = mode,
                     direction = direction))
}

# Adds the gallery to a widget and returns the widget with the picture grid
# below it (a browsable tag list). Items without a basis use the widget's
# view basis (NGLVieweR_mole(orient = TRUE)).
.gallery <- function(NGLVieweR, items, ncol = 3, hide_base = FALSE, hint = NULL,
                     factor = 1, start = 1) {
  cid <- sprintf("ouroboros-gallery-%d-%d", Sys.getpid(), .gallery_counter())
  b <- NGLVieweR$x$ouroboros$view$basis
  s <- NGLVieweR$ouroboros_view
  items <- lapply(items, function(it) {
    comps <- it$components %||% list()
    view_input <- function() {
      atoms <- c(if (!isTRUE(hide_base)) list(s$atoms),
                 lapply(comps, function(cp) cp$view_atoms))
      atoms <- Filter(Negate(is.null), atoms)
      list(atoms = if (length(atoms)) do.call(rbind, atoms),
           objs = lapply(comps, function(cp) cp$view_points),
           extras = lapply(comps, function(cp) if (identical(cp$ext, "shape")) .shape_points(cp)))
    }
    if (!is.null(s) && is.null(it$basis)) {
      # each item gets its own view, as NGLVieweR_mole() does for a widget
      vi <- view_input()
      v <- .view_compute(vi$atoms, vi$objs, vi$extras, s$orient, s$view, s$tilt, s$rotate, s$fill,
                         pad = s$pad %||% .view_atom_pad, styles = .style_radii(s))
      if (!is.null(v$basis)) it$basis <- I(as.numeric(v$basis))
      if (is.null(it$focus)) it$fit <- v$fit
    } else if (!is.null(s) && is.null(it$focus) && is.null(it$fit)) {
      # an item with its own basis keeps it, and gets the zoom fit for it
      vi <- view_input()
      it$fit <- .view_compute(vi$atoms, vi$objs, vi$extras, fill = s$fill, pad = s$pad %||% .view_atom_pad,
                              basis = as.numeric(it$basis))$fit
    } else if (is.null(it$basis) && !is.null(b)) {
      it$basis <- I(as.numeric(b))
    }
    it$components <- lapply(comps, function(cp) { cp$view_points <- NULL; cp$view_atoms <- NULL; cp })
    it
  })
  w <- .add_action(NGLVieweR, list(type = "gallery", container = cid,
                                   ncol = as.integer(ncol), items = items,
                                   hideBase = isTRUE(hide_base), hint = hint,
                                   factor = factor, start = as.integer(start)))
  htmltools::browsable(htmltools::tagList(w, htmltools::div(id = cid)))
}

# A density surface coloured by a potential (as addMep()) as a gallery
# component
.gallery_mep <- function(density, potential, isolevel = 0.002, domain = NULL,
                         colorScale = "rwb", opacity = 0.7, name = "mep", digits = 4,
                         param = list(), material = NULL) {
  if (missing(opacity)) opacity <- NULL
  .check_edge(density, isolevel)
  if (is.null(domain)) domain <- mep_domain(density, potential, isolevel)
  colorScale <- .resolve_scale(colorScale, "potential")
  list(ext = "mep", name = name, view_points = .cube_shell_points(density, isolevel, "positive"),
       density = .cube_text(density, digits = digits),
       potential = .cube_text(potential, digits = digits),
       param = utils::modifyList(utils::modifyList(
         list(isolevelType = "value", isolevel = isolevel, opacity = 0.7, name = name,
              colorScale = colorScale, colorDomain = I(as.numeric(domain))),
         .with_material(list(), material, opacity)), param))
}

#' Several viewers as one gallery
#'
#' Combines Ouroboros viewers (from [NGLVieweR_mole()] and the `add*()`
#' functions, e.g. `NGLVieweR_mole(mf) |> addMep(mf) |> addAtomValues(q)`)
#' into one interactive viewer with a grid of pictures below it. Every view
#' is drawn in turn in the same viewer and kept as a picture; clicking a
#' picture loads that view into the viewer, with its own orientation and
#' zoom. A page shows many 3D views this way with one viewer: browsers allow
#' only about 16 WebGL contexts per page and NGL uses up to 3 per viewer, so
#' more than about four separate viewers on a page can fail to render.
#'
#' Each view keeps its structures, representations, surfaces, shapes
#' (dipole arrows, field lines), atom colours and labels, animations and
#' visibility toggles. Toggles act on components by name (`names =`);
#' toggles of structures (`structure =`) do not carry over. Stage settings
#' and controls are those of the first view.
#'
#' @param views A list of NGLVieweR widgets made with Ouroboros, best named
#'   (the names are the titles).
#' @param titles,captions Text above and below each picture (HTML allowed).
#' @param ncol Number of pictures per row.
#' @param start The view shown in the viewer at the start.
#' @param factor Resolution of the pictures relative to the viewer.
#' @param hint Text above the pictures once they are ready.
#' @param labels Text shown at the top of the viewer while a view is in it
#'   (HTML allowed; one per view), e.g. the name of the molecule. `NULL`:
#'   none.
#' @param width Width of the viewer (CSS, e.g. `"90%"`); `NULL` keeps the
#'   width of the first view (the htmlwidgets default is 960 px).
#' @param aspect Width-to-height ratio of the viewer. With a relative
#'   `width`, the height then follows the width when the page is resized.
#'   `NULL` keeps the height of the first view.
#' @return A browsable tag list: the viewer and the picture grid.
#' @seealso [NGLVieweR_mole()], [addVisibilityToggle()].
#' @examples
#' m <- molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
#'               c(0.1173, -0.4692, -0.4692))
#' views <- list(charges = NGLVieweR_mole(m) |> addAtomValues(c(-0.7, 0.35, 0.35)),
#'               dipole = NGLVieweR_mole(m) |> addDipole(c(0, 0, -1.9), origin = c(0, 0, 0)))
#' g <- NGLVieweR_gallery(views)
#' @export
NGLVieweR_gallery <- function(views, titles = names(views), captions = NULL,
                              ncol = min(3L, length(views)), start = 1, factor = 1,
                              hint = NULL, labels = NULL, width = NULL, aspect = NULL) {
  if (inherits(views, "htmlwidget")) views <- list(views)
  if (!length(views)) stop("give at least one view.", call. = FALSE)
  ok <- vapply(views, function(v) inherits(v, "NGLVieweR"), NA)
  if (!all(ok)) stop("every view must be an NGLVieweR widget.", call. = FALSE)
  n <- length(views)
  titles <- rep_len(if (is.null(titles)) sprintf("view %d", seq_len(n)) else titles, n)
  captions <- rep_len(if (is.null(captions)) "" else captions, n)
  if (start < 1 || start > n) stop("start must be between 1 and ", n, ".", call. = FALSE)
  items <- lapply(seq_len(n), function(k) .gallery_view_item(views[[k]], titles[[k]], captions[[k]]))
  if (!is.null(labels)) {
    labels <- rep_len(as.character(labels), n)
    for (k in seq_len(n)) items[[k]]$label <- labels[[k]]
  }
  base <- views[[1]]
  if (!is.null(width)) base$width <- width
  if (!is.null(aspect)) {
    if (!is.numeric(aspect) || length(aspect) != 1 || !(aspect > 0)) {
      stop("aspect must be a positive number (width / height).", call. = FALSE)
    }
    base$x$ouroboros$aspect <- as.numeric(aspect)
  }
  base$x$ouroboros$actions <- list()
  base$ouroboros_view <- NULL                    # each item has its own view
  base$x$ouroboros$view$basis <- items[[1]]$basis
  base$x$ouroboros$view$fit <- items[[1]]$fit
  cid <- sprintf("ouroboros-gallery-%d-%d", Sys.getpid(), .gallery_counter())
  w <- .add_action(base, list(type = "gallery", container = cid, ncol = as.integer(ncol),
                              items = items, hideBase = TRUE, hint = hint, factor = factor,
                              start = as.integer(start)))
  htmltools::browsable(htmltools::tagList(w, htmltools::div(id = cid)))
}

# One viewer as a gallery item: its structures with their representations,
# its actions, and its view (basis and zoom fit, as the viewer would use)
.gallery_view_item <- function(w, title, caption) {
  if (is.function(w$preRenderHook)) w <- w$preRenderHook(w)
  structures <- lapply(seq_along(w$x$structures), function(i) {
    st <- w$x$structures[[i]]
    if (!identical(st$type, "file")) {
      stop("gallery views need structures loaded from data (NGLVieweR_mole(), ",
           "addMole()), not '", st$type, "' structures.", call. = FALSE)
    }
    ar <- st$addRepresentation
    reps <- if (length(ar$type)) Map(function(t, v) list(type = t, param = v %||% list()),
                                     ar$type, ar$values)
    list(data = st$data, ext = st$file_ext, name = sprintf("structure %d", i),
         representations = unname(reps %||% list()))
  })
  actions <- w$x$ouroboros$actions %||% list()
  types <- vapply(actions, function(a) a$type %||% "", "")
  if (any(types == "gallery")) stop("a gallery cannot contain another gallery.", call. = FALSE)
  if (any(vapply(actions[types == "toggle"], function(a) length(a$structure) > 0, NA))) {
    warning("toggles of structures do not work in a gallery; use names = ...", call. = FALSE)
  }
  view <- w$x$ouroboros$view %||% list()
  item <- list(title = title, caption = caption, structures = structures, actions = actions)
  if (!is.null(view$basis)) item$basis <- I(as.numeric(view$basis))
  if (!is.null(view$fit)) item$fit <- view$fit
  item
}
