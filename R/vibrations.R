# Vibrational spectra: infrared intensities and Raman activities of the
# harmonic normal modes, broadened spectra, and a gallery of the modes.
#
# The intensities need the derivatives of the dipole moment and of the
# polarisability along each normal coordinate Q_k. PySCF's core has neither,
# so they are taken as central differences: the geometry is displaced by
# +-step along Q_k, and at each geometry the dipole comes from the SCF and
# the static polarisability from the coupled-perturbed (CPHF/CPKS) equations
# solved with mf$gen_response(), as in pyscf-properties'
# polarizability.rhf. That is 2 SCF + 2 CPHF solutions per mode.

#' Infrared intensities and Raman activities of normal modes
#'
#' Computes, for every harmonic normal mode, the infrared intensity and the
#' Raman activity from the derivatives of the dipole moment and of the
#' static polarisability along the normal coordinate. The derivatives are
#' central differences: the geometry is displaced by `+-step` along each
#' mass-weighted normal coordinate Q, and at each displaced geometry the SCF
#' is converged (starting from the density at the reference geometry) and
#' the polarisability solved from the coupled-perturbed equations (CPHF for
#' HF, CPKS for DFT, through `mf$gen_response()`). That is two SCF and two
#' CPHF solutions per mode. Needs 'RPySCF'.
#'
#' With the normal coordinate Q in units of length times amu^(1/2):
#'
#' * infrared intensity
#'   \eqn{A = N_A / (12 \epsilon_0 c^2) |d\mu/dQ|^2}, in km/mol (one unit
#'   e^2/amu of \eqn{|d\mu/dQ|^2} is 974.9 km/mol);
#' * Raman activity \eqn{S = 45 a'^2 + 7 \gamma'^2} in Angstrom^4/amu, with
#'   the mean \eqn{a'} and the anisotropy \eqn{\gamma'} of the polarisability
#'   derivative;
#' * depolarisation ratio (plane-polarised light)
#'   \eqn{\rho = 3 \gamma'^2 / (45 a'^2 + 4 \gamma'^2)}, 3/4 for modes that
#'   are not totally symmetric.
#'
#' Modes forbidden by symmetry come out at numerical zero (about 1e-5 or
#' less), which is a check of the calculation rather than an input. For a
#' degenerate set, the intensity of the set is the sum over its members.
#'
#' @param mf A converged closed-shell PySCF mean-field object (RHF or RKS) at
#'   the geometry of the harmonic analysis.
#' @param modes A [harmonic_analysis()] result for `mf`; computed (with the
#'   analytic Hessian) if `NULL`.
#' @param which Indices of the modes to compute (default all).
#' @param step Displacement along Q in Angstrom amu^(1/2). 0.01 moves a
#'   hydrogen atom by about 0.01 Angstrom.
#' @param raman Also compute the polarisability derivatives (the Raman
#'   activities); `FALSE` halves the cost.
#' @param conv_tol SCF convergence threshold at the displaced geometries.
#' @param cphf_tol Convergence threshold of the CPHF equations.
#' @param verbose Print the progress per mode.
#' @return A data frame of class `vib_intensities` with `mode`,
#'   `wavenumber` (cm^-1), `ir_intensity` (km/mol), and with `raman = TRUE`
#'   `raman_activity` (Angstrom^4/amu) and `depolarization`; with the
#'   attributes `dipole_derivative` (`[mode, xyz]`, e amu^(-1/2)),
#'   `polarizability_derivative` (`[mode, 3, 3]`, Angstrom^2 amu^(-1/2)) and
#'   `step`.
#' @seealso [harmonic_analysis()], [vib_spectrum()],
#'   [normal_mode_gallery()].
#' @examples
#' \dontrun{
#' mol <- RPySCF::gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
#'                      basis = "6-31g*", verbose = 0L)
#' mf <- RPySCF::scf_RHF(mol)
#' mf$kernel()
#' modes <- harmonic_analysis(mf)
#' vibrational_intensities(mf, modes)
#' }
#' @export
vibrational_intensities <- function(mf, modes = NULL, which = NULL, step = 0.01,
                                    raman = TRUE, conv_tol = 1e-11, cphf_tol = 1e-8,
                                    verbose = FALSE) {
  .need_rpyscf()
  .check_closed_shell(mf)
  if (is.null(modes)) modes <- harmonic_analysis(mf)
  nm <- modes$norm_mode
  nu <- modes$freq_wavenumber
  if (is.null(which)) which <- seq_along(nu)
  if (!all(which %in% seq_along(nu))) {
    stop("'which' must be mode numbers from 1 to ", length(nu), ".", call. = FALSE)
  }
  bohr <- .BOHR_ANGSTROM
  mol <- .as_mole(mf)
  X0 <- reticulate::py_to_r(mol$atom_coords())       # Bohr
  dm0 <- mf$make_rdm1()
  h <- step / bohr                                   # step in Bohr amu^(1/2)
  at <- function(X) {
    m2 <- mol$set_geom_(X, unit = "Bohr", inplace = FALSE)
    f <- mf$copy()$reset(m2)
    f$conv_tol <- conv_tol
    f$verbose <- 0L
    reticulate::py_capture_output(f$kernel(dm0 = dm0))
    if (!isTRUE(reticulate::py_to_r(f$converged))) {
      warning("SCF not converged at a displaced geometry.", call. = FALSE)
    }
    list(mu = as.vector(reticulate::py_to_r(f$dip_moment(unit = "AU", verbose = 0L))),
         alpha = if (raman) .polarizability(f, tol = cphf_tol))
  }
  dmu <- matrix(NA_real_, length(which), 3)
  dal <- array(NA_real_, c(length(which), 3, 3))
  t0 <- Sys.time()
  for (j in seq_along(which)) {
    d <- nm[which[j], , ]
    p <- at(X0 + h * d)
    m <- at(X0 - h * d)
    dmu[j, ] <- (p$mu - m$mu) / (2 * h)              # e amu^(-1/2)
    if (raman) dal[j, , ] <- (p$alpha - m$alpha) / (2 * h) * bohr^2  # A^2 amu^(-1/2)
    if (isTRUE(verbose)) {
      message(sprintf("mode %d (%.1f cm-1) done, %.0f s", which[j], nu[which[j]],
                      as.numeric(Sys.time() - t0, units = "secs")))
    }
  }
  out <- data.frame(mode = which, wavenumber = nu[which],
                    ir_intensity = .IR_KM_MOL * rowSums(dmu^2))
  if (raman) {
    inv <- t(apply(dal, 1, function(a) {
      a <- (a + t(a)) / 2
      mean <- sum(diag(a)) / 3
      g2 <- 0.5 * ((a[1, 1] - a[2, 2])^2 + (a[2, 2] - a[3, 3])^2 + (a[3, 3] - a[1, 1])^2) +
        3 * (a[1, 2]^2 + a[2, 3]^2 + a[1, 3]^2)
      c(45 * mean^2, g2)
    }))
    out$raman_activity <- inv[, 1] + 7 * inv[, 2]
    den <- inv[, 1] + 4 * inv[, 2]
    out$depolarization <- ifelse(out$raman_activity > 1e-6 * max(out$raman_activity, 1e-300),
                                 3 * inv[, 2] / den, NA_real_)
  }
  attr(out, "dipole_derivative") <- dmu
  attr(out, "polarizability_derivative") <- if (raman) dal
  attr(out, "step") <- step
  class(out) <- c("vib_intensities", "data.frame")
  out
}

#' @export
print.vib_intensities <- function(x, ...) {
  cat("<vib_intensities> ", nrow(x), " modes; IR in km/mol",
      if (!is.null(x$raman_activity)) ", Raman activity in A^4/amu", "\n", sep = "")
  y <- as.data.frame(unclass(x)[names(x)])
  y$wavenumber <- round(y$wavenumber, 1)
  print(y, row.names = FALSE, digits = 4)
  invisible(x)
}

#' Broadened infrared and Raman spectra
#'
#' `vib_spectrum()` broadens the sticks of [vibrational_intensities()] with
#' Lorentzians (or Gaussians) whose height is the stick intensity, as
#' [td_spectrum()] does for electronic spectra. `plot_vib_spectrum()` draws
#' a spectrum with its sticks; a named list of spectra is drawn in one
#' plot in different colours, and spectra of both types (IR and Raman) in
#' two panels.
#'
#' Harmonic frequencies are above the observed fundamentals (HF by about
#' 10 %); `scale` multiplies the wavenumbers, e.g. 0.9 for HF/6-31G*.
#'
#' @param x A [vibrational_intensities()] result, or a data frame with
#'   `wavenumber` and `ir_intensity` and/or `raman_activity` (and optionally
#'   `mode` and `symmetry`, used in the hover texts).
#' @param type `"IR"` or `"Raman"`.
#' @param fwhm Full width at half maximum of the line shapes, in cm^-1.
#' @param shape `"lorentzian"` or `"gaussian"`.
#' @param scale Scale factor of the wavenumbers.
#' @param range Wavenumber range; by default 0 to the highest mode + 5 fwhm.
#' @param npoints Number of points of the broadened spectrum.
#' @param spectrum A `vib_spectrum`, or a named list of them.
#' @param colors Named colours for a list of spectra (default: a palette).
#' @param reference Reference wavenumbers drawn as dashed vertical lines: a
#'   numeric vector or a data frame with `value` and `label`.
#' @param reverse Draw the wavenumber axis from high to low, as infrared
#'   spectra usually are.
#' @param breaks,minor_breaks Spacing of the labelled (long) and of the
#'   unlabelled (short) ticks of the wavenumber axis, in cm^-1.
#' @param interactive Return an interactive 'plotly' version with hover
#'   texts; default `getOption("Ouroboros.interactive", FALSE)`.
#' @return `vib_spectrum()`: a list of class `vib_spectrum` with `sticks`
#'   (`mode`, `wavenumber`, `intensity`, `symmetry`), `spectrum`
#'   (`wavenumber`, `intensity`), `type`, `unit`, `fwhm`, `scale`.
#'   `plot_vib_spectrum()`: a ggplot object (or a plotly object with
#'   `interactive = TRUE`).
#' @examples
#' x <- data.frame(mode = 1:3, wavenumber = c(1650, 3800, 3900),
#'                 ir_intensity = c(100, 10, 60), raman_activity = c(5, 120, 40))
#' ir <- vib_spectrum(x, "IR")
#' ir
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   # print(p) draws it; the Raman unit has a superscript 4, which the
#'   # plain pdf() device cannot draw (see the Plots note in ?Ouroboros)
#'   p <- plot_vib_spectrum(list(IR = ir, Raman = vib_spectrum(x, "Raman")))
#' }
#' @export
vib_spectrum <- function(x, type = c("IR", "Raman"), fwhm = 10,
                         shape = c("lorentzian", "gaussian"), scale = 1,
                         range = NULL, npoints = 2000) {
  type <- match.arg(type)
  shape <- match.arg(shape)
  col <- if (type == "IR") "ir_intensity" else "raman_activity"
  if (!is.data.frame(x) || is.null(x$wavenumber) || is.null(x[[col]])) {
    stop("vib_spectrum: 'x' needs columns 'wavenumber' and '", col, "'.", call. = FALSE)
  }
  sticks <- data.frame(mode = x$mode %||% seq_len(nrow(x)),
                       wavenumber = scale * x$wavenumber,
                       intensity = x[[col]],
                       symmetry = if (is.null(x$symmetry)) "" else as.character(x$symmetry))
  sticks <- sticks[sticks$wavenumber > 0, , drop = FALSE]
  if (is.null(range)) range <- c(0, max(sticks$wavenumber) + 5 * fwhm)
  grid <- seq(range[1], range[2], length.out = npoints)
  hw <- fwhm / 2
  sigma <- fwhm / (2 * sqrt(2 * log(2)))
  f <- if (shape == "lorentzian") function(d) hw^2 / (d^2 + hw^2) else
    function(d) exp(-d^2 / (2 * sigma^2))
  intensity <- vapply(grid, function(g) sum(sticks$intensity * f(g - sticks$wavenumber)), 0)
  structure(list(sticks = sticks, spectrum = data.frame(wavenumber = grid, intensity = intensity),
                 type = type, unit = if (type == "IR") "km/mol" else "\u00c5\u2074/amu",
                 fwhm = fwhm, shape = shape, scale = scale),
            class = "vib_spectrum")
}

#' @export
print.vib_spectrum <- function(x, ...) {
  cat("<vib_spectrum> ", x$type, ", ", nrow(x$sticks), " modes, ", x$shape, " FWHM ",
      x$fwhm, " cm-1", if (x$scale != 1) paste0(", scaled by ", x$scale), "\n", sep = "")
  st <- x$sticks[x$sticks$intensity > 1e-3 * max(x$sticks$intensity), , drop = FALSE]
  print(utils::head(st, 15), row.names = FALSE, digits = 4)
  invisible(x)
}

#' @rdname vib_spectrum
#' @export
plot_vib_spectrum <- function(spectrum, colors = NULL, reference = NULL, reverse = FALSE,
                              breaks = 500, minor_breaks = 100,
                              interactive = getOption("Ouroboros.interactive", FALSE)) {
  .need_ggplot2()
  single <- inherits(spectrum, "vib_spectrum")
  specs <- if (single) list(spectrum) else spectrum
  if (!all(vapply(specs, inherits, NA, "vib_spectrum"))) {
    stop("plot_vib_spectrum: give a vib_spectrum or a list of them.", call. = FALSE)
  }
  if (is.null(names(specs))) names(specs) <- if (single) "" else paste("spectrum", seq_along(specs))
  types <- vapply(specs, function(s) s$type, "")
  # panel = the quantity (panel title), its unit is the y-axis title
  panel_of <- function(s) if (s$type == "IR") "IR intensity" else "Raman activity"
  unit_of <- c("IR intensity" = "km/mol", "Raman activity" = "\u00c5\u2074/amu")
  lab <- factor(names(specs), levels = names(specs))
  sticks <- do.call(rbind, Map(function(sp, nm) {
    r <- range(sp$spectrum$wavenumber)
    st <- sp$sticks[sp$sticks$wavenumber >= r[1] & sp$sticks$wavenumber <= r[2] &
                      sp$sticks$intensity > 1e-4 * max(sp$sticks$intensity), , drop = FALSE]
    cbind(st, series = rep(nm, nrow(st)), panel = rep(panel_of(sp), nrow(st)))
  }, specs, lab))
  curve <- do.call(rbind, Map(function(sp, nm) cbind(sp$spectrum, series = nm,
                                                     panel = panel_of(sp)), specs, lab))
  sticks$text <- sprintf("%s%smode %d%s<br>%.1f cm<sup>-1</sup><br>%.3g %s", sticks$series,
                         ifelse(sticks$series == "", "", " "), sticks$mode,
                         ifelse(sticks$symmetry == "", "", paste0(" (", sticks$symmetry, ")")),
                         sticks$wavenumber, sticks$intensity,
                         ifelse(grepl("^IR", sticks$panel), "km/mol", "\u00c5\u2074/amu"))
  # one colour per series unless all series have different types (IR + Raman)
  by_series <- !single && anyDuplicated(types) > 0
  panels <- unique(curve$panel)
  xr <- range(curve$wavenumber)
  xlab <- "Wavenumber (cm\u207b\u00b9)"
  if (!isTRUE(interactive)) {
    curve$unit <- factor(unit_of[curve$panel], levels = unit_of[panels])
    sticks$unit <- factor(unit_of[sticks$panel], levels = unit_of[panels])
    p <- .vib_panel(sticks, curve, by_series, colors, reference) +
      ggplot2::scale_x_continuous(
        breaks = .tick_seq(xr, breaks), minor_breaks = .tick_seq(xr, minor_breaks),
        guide = ggplot2::guide_axis(minor.ticks = TRUE),
        transform = if (isTRUE(reverse)) "reverse" else "identity") +
      ggplot2::labs(x = xlab) +
      ggplot2::theme(strip.text = ggplot2::element_text(face = "bold", hjust = 0,
                                                        size = ggplot2::rel(1.05)))
    if (length(panels) > 1) {
      # units: strips on the left, outside, as the y-axis title of each panel;
      # quantities: a title above each panel
      titles <- data.frame(unit = factor(unit_of[panels], levels = unit_of[panels]),
                           label = panels)
      p <- p + ggplot2::facet_grid(rows = ggplot2::vars(.data$unit), scales = "free_y",
                                   switch = "y") +
        ggplot2::geom_text(data = titles, ggplot2::aes(label = .data$label),
                           x = if (isTRUE(reverse)) Inf else -Inf, y = Inf,
                           hjust = 0, vjust = -0.7, fontface = "bold", size = 3.9,
                           inherit.aes = FALSE) +
        ggplot2::coord_cartesian(clip = "off") +
        ggplot2::labs(y = NULL) +
        ggplot2::theme(strip.placement = "outside",
                       strip.text.y.left = ggplot2::element_text(angle = 90, face = "plain",
                                                                 hjust = 0.5,
                                                                 size = ggplot2::rel(1.1)),
                       panel.spacing.y = ggplot2::unit(2.2, "lines"),
                       plot.margin = ggplot2::margin(22, 6, 6, 6),
                       # room for the first panel title below a plot title/subtitle
                       plot.title = ggplot2::element_text(margin = ggplot2::margin(b = 18)),
                       plot.subtitle = ggplot2::element_text(margin = ggplot2::margin(t = -12, b = 18)))
    } else {
      p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$panel)) +
        ggplot2::labs(y = unit_of[[panels]])
    }
    return(p)
  }
  if (!requireNamespace("plotly", quietly = TRUE)) {
    stop("interactive = TRUE needs the 'plotly' package.", call. = FALSE)
  }
  # plotly: one ggplotly per panel, with its own y title, stacked with a
  # shared x axis; the ticks are set in the plotly layout
  ws <- lapply(seq_along(panels), function(i) {
    pn <- panels[i]
    g <- .vib_panel(sticks[sticks$panel == pn, , drop = FALSE], curve[curve$panel == pn, ],
                    by_series, colors, reference) + ggplot2::labs(x = xlab, y = unit_of[[pn]])
    w <- .interactive_plot(g, TRUE)
    if (i > 1) w <- plotly::style(w, showlegend = FALSE)
    w
  })
  w <- if (length(ws) > 1) plotly::subplot(ws, nrows = length(ws), shareX = TRUE, titleX = TRUE,
                                           titleY = TRUE, margin = 0.06) else ws[[1]]
  ax <- list(tickmode = "linear", tick0 = 0, dtick = breaks, ticks = "outside", ticklen = 7,
             minor = list(dtick = minor_breaks, tick0 = 0, ticks = "outside", ticklen = 3,
                          showgrid = TRUE),
             autorange = if (isTRUE(reverse)) "reversed" else TRUE)
  keys <- grep("^xaxis", names(w$x$layout), value = TRUE)
  if (!length(keys)) keys <- "xaxis"
  args <- stats::setNames(lapply(keys, function(k) utils::modifyList(w$x$layout[[k]] %||% list(), ax)),
                          keys)
  w <- do.call(plotly::layout, c(list(w), args))
  # the quantities as titles above the panels
  b <- plotly::plotly_build(w)
  ykeys <- sort(grep("^yaxis[0-9]*$", names(b$x$layout), value = TRUE))
  ann <- lapply(seq_along(panels), function(i) {
    dom <- b$x$layout[[ykeys[min(i, length(ykeys))]]]$domain %||% c(0, 1)
    list(text = sprintf("<b>%s</b>", panels[i]), x = 0, xref = "paper", xanchor = "left",
         y = dom[2], yref = "paper", yanchor = "bottom", showarrow = FALSE,
         font = list(size = 14))
  })
  plotly::layout(w, annotations = c(b$x$layout$annotations %||% list(), ann),
                 margin = list(t = 40))
}

# One spectrum panel (sticks + curve) without axis titles and x scale
.vib_panel <- function(sticks, curve, by_series, colors, reference) {
  p <- ggplot2::ggplot()
  if (!is.null(reference)) {
    ref <- if (is.data.frame(reference)) reference else
      data.frame(value = reference, label = names(reference) %||% "")
    ref$text <- ref$label
    p <- p + suppressWarnings(ggplot2::geom_vline(
      data = ref, ggplot2::aes(xintercept = .data$value, text = .data$text),
      linetype = "dashed", colour = "grey55", linewidth = 0.4))
  }
  if (by_series) {
    p <- p + suppressWarnings(ggplot2::geom_segment(
      data = sticks, ggplot2::aes(x = .data$wavenumber, xend = .data$wavenumber, y = 0,
                                  yend = .data$intensity, colour = .data$series,
                                  text = .data$text), alpha = 0.6)) +
      ggplot2::geom_line(data = curve, ggplot2::aes(x = .data$wavenumber, y = .data$intensity,
                                                    colour = .data$series), linewidth = 0.7)
    p <- p + if (!is.null(colors)) ggplot2::scale_colour_manual(values = colors, name = NULL)
    else ggplot2::labs(colour = NULL)
  } else {
    p <- p + suppressWarnings(ggplot2::geom_segment(
      data = sticks, ggplot2::aes(x = .data$wavenumber, xend = .data$wavenumber, y = 0,
                                  yend = .data$intensity, text = .data$text), colour = "grey40")) +
      ggplot2::geom_line(data = curve, ggplot2::aes(x = .data$wavenumber, y = .data$intensity),
                         colour = "#2166ac", linewidth = 0.7)
  }
  p + ggplot2::theme_minimal() +
    ggplot2::theme(axis.ticks.x = ggplot2::element_line(colour = "grey30"),
                   axis.ticks.length.x = ggplot2::unit(5, "pt"),
                   axis.minor.ticks.length.x = ggplot2::unit(2.5, "pt"),
                   panel.grid.minor.x = ggplot2::element_line(colour = "grey94"))
}

# Tick positions: multiples of `step` covering the range
.tick_seq <- function(range, step) seq(floor(range[1] / step) * step, ceiling(range[2] / step) * step, by = step)

#' Gallery of normal modes
#'
#' All (or some) normal modes of a molecule as a grid of pictures with one
#' interactive viewer: clicking a picture shows that mode animated, with
#' arrows for the displacements. Each mode is an animation from
#' [normal_mode_frames()]. Built on the same gallery as
#' [NGLVieweR_gallery()], so the page needs only one WebGL viewer however
#' many modes it shows.
#'
#' @param x The molecule: a PySCF mean-field object or Mole, or anything
#'   [as_molecule()] accepts, in the geometry of the harmonic analysis.
#' @param modes A [harmonic_analysis()] result (computed from `x` if `NULL`
#'   and `x` is a PySCF object).
#' @param which Indices of the modes to show (default all).
#' @param titles Titles of the pictures (HTML), one per mode in `which`;
#'   default "k. wavenumber cm^-1".
#' @param captions Captions (HTML) below the titles, e.g. the symmetry
#'   species and intensities; default none.
#' @param arrows Draw the displacement arrows.
#' @param arrow_color Colour of the arrows.
#' @param amplitude Largest atomic displacement of the animation, in
#'   Angstrom.
#' @param nframes,timeout Frames per vibrational period and milliseconds per
#'   frame.
#' @param ncol Number of pictures per row.
#' @param view Starting orientation of every picture, as in
#'   [NGLVieweR_mole()]; each picture gets the view of the molecule, so the
#'   orientation is the same for all modes.
#' @param tilt Tilt of the three-quarter view in degrees, or `"auto"`
#'   (default): 40 degrees for a planar molecule, so that displacements
#'   out of the plane are seen at 64 % of their length and those in the
#'   plane at 77 %; otherwise the rule of [NGLVieweR_mole()].
#' @param width,height Size of the viewer.
#' @param hint Text above the pictures (HTML), or `NULL`.
#' @return A browsable 'htmltools' tag list (viewer and picture grid), for
#'   example for [save_html_page()].
#' @seealso [harmonic_analysis()], [addNormalMode()],
#'   [vibrational_intensities()].
#' @examples
#' water <- molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
#'                   c(0.1173, -0.4692, -0.4692))
#' # three hand-made modes in place of a harmonic analysis
#' nm <- array(0, c(3, 3, 3))
#' nm[1, , ] <- rbind(c(0, 0, -0.07), c(0, 0.42, 0.56), c(0, -0.42, 0.56))
#' nm[2, , ] <- rbind(c(0, 0, 0.05), c(0, 0.58, -0.40), c(0, -0.58, -0.40))
#' nm[3, , ] <- rbind(c(0, 0.07, 0), c(0, -0.56, 0.43), c(0, -0.56, -0.43))
#' modes <- list(freq_wavenumber = c(1600, 3650, 3750), norm_mode = nm)
#' g <- normal_mode_gallery(water, modes, ncol = 3)
#' @export
normal_mode_gallery <- function(x, modes = NULL, which = NULL, titles = NULL, captions = NULL,
                                arrows = TRUE, arrow_color = "#CC3311", amplitude = 0.3,
                                nframes = 20, timeout = 40, ncol = 6,
                                view = getOption("Ouroboros.view", "three-quarter"),
                                tilt = "auto", width = "640px", height = "440px",
                                hint = paste("Click a picture to animate that mode.",
                                             if (arrows) "Arrows: the displacement;",
                                             "key r resets the view.")) {
  if (is.null(modes)) {
    if (!inherits(x, "python.builtin.object")) {
      stop("give 'modes' (a harmonic_analysis() result), or a PySCF object as 'x'.",
           call. = FALSE)
    }
    modes <- harmonic_analysis(x)
  }
  nm <- modes$norm_mode
  nu <- modes$freq_wavenumber
  if (is.null(which)) which <- seq_along(nu)
  m <- as_molecule(x)
  if (is.null(attr(m, "bonds"))) m <- guess_bonds(m)
  if (dim(nm)[2] != nrow(m)) {
    stop("'modes' has ", dim(nm)[2], " atoms, the molecule ", nrow(m), ".", call. = FALSE)
  }
  if (is.null(titles)) {
    titles <- sprintf("%d. %.0f cm<sup>&minus;1</sup>", which, nu[which])
  }
  if (is.null(captions)) captions <- rep("", length(which))
  if (length(titles) != length(which) || length(captions) != length(which)) {
    stop("'titles' and 'captions' need one entry per mode shown.", call. = FALSE)
  }
  xyz <- as.matrix(m[c("x", "y", "z")])
  items <- lapply(seq_along(which), function(j) {
    k <- which[j]
    traj <- .gallery_trajectory(normal_mode_frames(m, nm[k, , ], amplitude = amplitude,
                                                   nframes = nframes),
                                param = list(radiusSize = 0.12, aspectRatio = 2),
                                timeout = timeout, name = "mode")
    # the atoms set the view of the item (orientation, tilt and zoom), as for
    # a molecule; without them the gallery has no atoms (hide_base) and
    # falls back to the identity view, face-on for a planar molecule
    traj$view_atoms <- xyz
    comps <- list(traj)
    if (isTRUE(arrows)) comps <- c(comps, list(.mode_arrows(m, nm[k, , ], color = arrow_color)))
    .gallery_item(titles[j], caption = captions[j], components = comps)
  })
  if (identical(tilt, "auto") && .is_flat(xyz)) tilt <- 40
  w <- NGLVieweR_mole(m, representation = NULL, width = width, height = height,
                      view = view, tilt = tilt) |>
    NGLVieweR::stageParameters(backgroundColor = "white")
  .gallery(w, items, ncol = ncol, hide_base = TRUE, hint = hint)
}

# ---- internal helpers -------------------------------------------------------

# Are the atoms (n x 3, Angstrom) in one plane (within `tol` of it)?
.is_flat <- function(xyz, tol = 0.2) {
  if (nrow(xyz) < 3) return(FALSE)
  X <- sweep(xyz, 2, colMeans(xyz))
  n <- svd(X)$v[, 3]
  max(abs(X %*% n)) < tol
}

.BOHR_ANGSTROM <- 0.529177210544
# N_A / (12 eps0 c^2) * e^2 / amu in km/mol: IR intensity per (e^2/amu)
.IR_KM_MOL <- 6.02214076e23 / (12 * 8.8541878188e-12 * 299792458^2) *
  1.602176634e-19^2 / 1.66053906892e-27 / 1e3

.check_closed_shell <- function(mf) {
  occ <- tryCatch(reticulate::py_to_r(mf$mo_occ), error = function(e) NULL)
  ok <- is.numeric(occ) && length(dim(occ)) <= 1 &&
    all(abs(occ - round(occ)) < 1e-8) && all(round(occ) %in% c(0, 2))
  if (!ok) {
    stop("vibrational_intensities() needs a converged closed-shell RHF/RKS object.",
         call. = FALSE)
  }
  invisible(TRUE)
}

# Static dipole polarisability (Bohr^3) of a closed-shell SCF from the
# coupled-perturbed equations, as pyscf-properties' polarizability.rhf.
.polarizability <- function(mf, tol = 1e-8, max_cycle = 50L) {
  np <- reticulate::import("numpy", convert = FALSE)
  cphf <- RPySCF::pyscf_import("scf.cphf")
  mol <- mf$mol
  C <- reticulate::py_to_r(mf$mo_coeff)
  occ_n <- reticulate::py_to_r(mf$mo_occ)            # 1-d arrays, kept as arrays
  occ <- as.vector(occ_n) > 0
  Co <- C[, occ, drop = FALSE]
  Cv <- C[, !occ, drop = FALSE]
  nv <- ncol(Cv)
  no <- ncol(Co)
  charges <- as.vector(reticulate::py_to_r(mol$atom_charges()))
  centre <- colSums(charges * reticulate::py_to_r(mol$atom_coords())) / sum(charges)
  mol$set_common_orig(centre)
  r <- reticulate::py_to_r(mol$intor_symmetric("int1e_r", comp = 3L))   # 3 x nao x nao
  h1 <- aperm(vapply(1:3, function(k) t(Cv) %*% r[k, , ] %*% Co, matrix(0, nv, no)),
              c(3, 1, 2))
  vresp <- mf$gen_response(hermi = 1L)
  # cphf.solve passes the trial vectors as an array (nset, nvir, nocc)
  fvind <- function(x) {
    x <- reticulate::py_to_r(x)
    x <- array(x, c(length(x) / (nv * no), nv, no))
    out <- vapply(seq_len(dim(x)[1]), function(k) {
      d <- Cv %*% (2 * x[k, , ]) %*% t(Co)         # 2: double occupancy
      d <- d + t(d)
      t(Cv) %*% reticulate::py_to_r(vresp(np$array(d))) %*% Co
    }, matrix(0, nv, no))
    np$array(aperm(out, c(3, 1, 2)))
  }
  res <- NULL
  reticulate::py_capture_output(
    res <- cphf$solve(fvind, reticulate::py_to_r(mf$mo_energy), occ_n, h1,
                      max_cycle = as.integer(max_cycle), tol = tol, verbose = 0L))
  mo1 <- array(reticulate::py_to_r(res[[1]]), dim(h1))
  a <- outer(1:3, 1:3, Vectorize(function(i, j) sum(h1[i, , ] * mo1[j, , ])))
  -(a + t(a)) * 2
}

# Displacement arrows of one mode as a shape (cylinder + cone per atom); the
# longest arrow is `length_max` Angstrom, atoms that hardly move get none.
.mode_arrows <- function(m, d, length_max = 0.75, head_radius = 0.07, head_length = 0.2,
                         radius = 0.025, color = "#CC3311", name = "displacements") {
  d <- matrix(as.numeric(d), ncol = 3)
  len <- sqrt(rowSums(d^2))
  s <- length_max / max(len)
  keep <- len * s > 0.08
  P1 <- as.matrix(m[keep, c("x", "y", "z")])
  P2 <- P1 + d[keep, , drop = FALSE] * s
  L <- sqrt(rowSums((P2 - P1)^2))
  hl <- pmin(head_length, 0.6 * L)
  base <- P2 - (P2 - P1) * (hl / L)
  seg <- function(a, b, r) data.frame(x1 = a[, 1], y1 = a[, 2], z1 = a[, 3],
                                      x2 = b[, 1], y2 = b[, 2], z2 = b[, 3],
                                      color = color, radius = r)
  .shape(cylinders = seg(P1, base, radius), cones = seg(base, P2, head_radius), name = name)
}
