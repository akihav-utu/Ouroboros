#' Add a trajectory
#'
#' Adds a sequence of geometries (frames) of one molecule and plays them as
#' an NGL trajectory: a geometry optimisation ([geomopt_trajectory()]), a
#' normal mode ([addNormalMode()]), a scan or an MD run. The frames are sent
#' as a multi-model PDB file (bonds from the first frame) and loaded by the
#' Ouroboros render hook with NGL's `asTrajectory` option.
#'
#' The widget's other molecules stay visible; start with
#' `NGLVieweR_mole(frames[[1]], representation = NULL)` to show only the
#' trajectory.
#'
#' @param NGLVieweR An NGLVieweR widget.
#' @param frames A list of molecules (anything [as_molecule()] accepts, all
#'   with the same atoms), a multi-frame XYZ file or text, or the result of
#'   [geomopt_trajectory()].
#' @param representation,param NGL representation and its parameters.
#' @param timeout Milliseconds per frame.
#' @param step Frames to advance per step.
#' @param interpolateType `""` (none), `"linear"` or `"spline"`
#'   interpolation between frames, with `interpolateStep` intermediate steps.
#' @param interpolateStep Number of interpolated steps.
#' @param mode `"loop"` or `"once"`.
#' @param direction `"forward"`, `"backward"` or `"bounce"`.
#' @param play Start playing.
#' @param name Name of the NGL component.
#' @return The widget.
#' @seealso [normal_mode_frames()], [write_pdb()].
#' @export
addTrajectory <- function(NGLVieweR, frames, representation = "ball+stick",
                          param = list(), timeout = 50, step = 1,
                          interpolateType = "", interpolateStep = 5,
                          mode = c("loop", "once"),
                          direction = c("forward", "backward", "bounce"),
                          play = TRUE, name = "trajectory") {
  mode <- match.arg(mode)
  direction <- match.arg(direction)
  frames <- .as_frames(frames)
  player <- list(step = as.integer(step), timeout = timeout,
                 interpolateType = interpolateType,
                 interpolateStep = as.integer(interpolateStep), mode = mode,
                 direction = direction)
  .add_action(NGLVieweR, list(
    type = "trajectory", name = name, ext = "pdb", data = write_pdb(frames),
    representations = list(list(type = representation, param = param)),
    player = player, play = isTRUE(play), nframes = length(frames)))
}

#' Normal mode animations
#'
#' `normal_mode_frames()` makes frames `x + sin(2 pi k / nframes) * d` along
#' a displacement `d`, scaled so that the largest atomic displacement is
#' `amplitude` Angstrom. `addNormalMode()` animates one mode of a
#' [harmonic_analysis()] result with [addTrajectory()], or one elastic
#' network mode of a protein ([anm_modes()]): then the whole structure moves
#' as a cartoon (every atom with the Calpha of its residue), the default
#' `amplitude` is 3 Angstrom, and `...` may hold `representation`, `color`,
#' `param`, `ligands` and the player settings of [addTrajectory()].
#'
#' @param x A molecule (the equilibrium geometry).
#' @param displacement Matrix `[atom, xyz]` of the mode.
#' @param amplitude Largest atomic displacement in Angstrom.
#' @param nframes Frames per period.
#' @param NGLVieweR An NGLVieweR widget.
#' @param mf A PySCF mean-field object (for the geometry, and for the
#'   harmonic analysis if `modes` is not given), or an [anm_modes()] result.
#' @param modes A [harmonic_analysis()] or [anm_modes()] result.
#' @param mode Number of the mode (1 = lowest frequency).
#' @param ... Further arguments of [addTrajectory()].
#' @return `normal_mode_frames()`: a list of `ouroboros_molecule`.
#'   `addNormalMode()`: the widget, with the frequency (cm^-1) in
#'   `attr(widget, "frequency")` (molecules) or the eigenvalue in
#'   `attr(widget, "eigenvalue")` (elastic network modes).
#' @examples
#' water <- molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
#'                   c(0.1173, -0.4692, -0.4692))
#' d <- rbind(c(0, 0, -0.07), c(0, 0.42, 0.56), c(0, -0.42, 0.56))
#' frames <- normal_mode_frames(water, d, amplitude = 0.2, nframes = 10)
#' length(frames)
#' @export
normal_mode_frames <- function(x, displacement, amplitude = 0.25, nframes = 20) {
  m <- as_molecule(x)
  d <- matrix(as.numeric(displacement), ncol = 3)
  if (nrow(d) != nrow(m)) {
    stop("'displacement' needs one row per atom (", nrow(m), ").", call. = FALSE)
  }
  scale <- amplitude / max(sqrt(rowSums(d^2)))
  if (is.null(attr(m, "bonds"))) m <- guess_bonds(m)
  lapply(seq_len(nframes) - 1L, function(k) {
    f <- m
    s <- sin(2 * pi * k / nframes) * scale
    f$x <- m$x + s * d[, 1]
    f$y <- m$y + s * d[, 2]
    f$z <- m$z + s * d[, 3]
    attr(f, "title") <- sprintf("frame %d", k + 1L)
    f
  })
}

#' @rdname normal_mode_frames
#' @export
addNormalMode <- function(NGLVieweR, mf, modes = NULL, mode = 1,
                          amplitude = 0.25, nframes = 20, ...) {
  anm <- if (inherits(modes, "anm_modes")) modes else if (inherits(mf, "anm_modes")) mf
  if (!is.null(anm)) {
    if (missing(amplitude)) amplitude <- 3
    return(.add_anm_mode(NGLVieweR, anm, mode, amplitude, nframes, ...))
  }
  if (is.null(modes)) modes <- harmonic_analysis(mf)
  nm <- modes$norm_mode
  if (mode < 1 || mode > dim(nm)[1]) {
    stop("'mode' must be from 1 to ", dim(nm)[1], ".", call. = FALSE)
  }
  frames <- normal_mode_frames(mf, nm[mode, , ], amplitude, nframes)
  w <- addTrajectory(NGLVieweR, frames, name = sprintf("mode %d", mode), ...)
  attr(w, "frequency") <- modes$freq_wavenumber[mode]
  w
}

.as_frames <- function(frames) {
  if (is.list(frames) && !is.data.frame(frames) && !is.null(frames$frames) &&
      is.list(frames$frames)) {
    frames <- frames$frames
  }
  if (is.character(frames)) frames <- read_xyz(frames, frame = NULL)
  if (!is.list(frames) || is.data.frame(frames) || length(frames) < 1) {
    stop("'frames' must be a list of molecules or a multi-frame XYZ file.",
         call. = FALSE)
  }
  frames <- lapply(frames, as_molecule)
  sym <- frames[[1]]$symbol
  same <- vapply(frames, function(f) identical(f$symbol, sym), TRUE)
  if (!all(same)) {
    stop("all frames must have the same atoms in the same order.", call. = FALSE)
  }
  frames
}
