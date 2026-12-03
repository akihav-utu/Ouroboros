#' Orbital energies and occupations
#'
#' A data frame of the orbitals of a mean-field result (or [molden_load()]
#' result): one row per orbital (and spin for unrestricted results).
#'
#' @param mf A PySCF mean-field object or a [molden_load()] result.
#' @return A data frame with `orbital` (R column number of `mo_coeff`),
#'   `spin` (`"alpha"`/`"beta"`, or `"both"` for restricted results),
#'   `energy` (Hartree), `energy_ev`, `occupation` and `label` (`"HOMO"`,
#'   `"LUMO+1"`, ... relative to each spin's HOMO and LUMO).
#' @seealso [plot_mo_levels()], [orbital_index()].
#' @export
mo_table <- function(mf) {
  e <- mf$mo_energy
  occ <- mf$mo_occ
  unrestricted <- is.list(e) || (is.matrix(e) && nrow(e) == 2)
  part <- function(en, oc, spin) {
    en <- as.vector(en)
    oc <- as.vector(oc)
    n <- length(en)
    homo <- max(which(oc > 0))
    lumo <- if (any(oc <= 0)) min(which(oc <= 0)) else NA
    i <- seq_len(n)
    lab <- ifelse(oc > 0, ifelse(i == homo, "HOMO", paste0("HOMO-", homo - i)),
                  ifelse(i == lumo, "LUMO", paste0("LUMO+", i - lumo)))
    data.frame(orbital = i, spin = spin, energy = en,
               energy_ev = en * .HARTREE2EV, occupation = oc, label = lab,
               stringsAsFactors = FALSE)
  }
  if (unrestricted) {
    get <- function(v, s) if (is.list(v)) v[[s]] else v[s, ]
    rbind(part(get(e, 1), get(occ, 1), "alpha"), part(get(e, 2), get(occ, 2), "beta"))
  } else {
    part(e, occ, "both")
  }
}

#' Orbital energy level diagram
#'
#' Draws the orbital energies around the HOMO-LUMO gap with 'ggplot2':
#' occupied levels in blue, virtual ones in grey, alpha and beta side by side
#' for unrestricted results. Given a named list of results (e.g. HF, PBE and
#' B3LYP for the same molecule), the methods are drawn as neighbouring
#' columns and dashed lines join the same orbital (by its position relative
#' to the HOMO) from one column to the next. If any of several results is
#' unrestricted, alpha and beta are drawn as two panels with one column per
#' method, so that the lines join orbitals of the same spin; a restricted
#' result then appears in both panels.
#'
#' @param mf A PySCF mean-field object, a [molden_load()] result, a
#'   [mo_table()], or a named list of these.
#' @param n Number of levels below the HOMO and above the LUMO to show.
#' @param unit `"eV"` or `"Hartree"`.
#' @param labels Label the levels (`HOMO`, `LUMO+1`, ...); with several
#'   columns only the last one is labelled.
#' @param connect Join the same orbital in neighbouring columns (several
#'   results only).
#' @param interactive Return an interactive 'plotly' version with hover
#'   texts; default `getOption("Ouroboros.interactive", FALSE)`.
#' @return A ggplot object (or a plotly object with `interactive = TRUE`).
#' @examples
#' tab <- function(e, nocc) data.frame(orbital = seq_along(e), spin = "both",
#'   energy = e, energy_ev = e * 27.2114, occupation = rep(c(2, 0), c(nocc, length(e) - nocc)),
#'   label = c(paste0("HOMO-", (nocc - 1):1), "HOMO", "LUMO",
#'             paste0("LUMO+", 1:(length(e) - nocc - 1))))
#' levels <- list(HF  = tab(c(-1.35, -0.71, -0.58, -0.50, 0.14, 0.20), 4),
#'                PBE = tab(c(-0.91, -0.47, -0.33, -0.25, 0.01, 0.08), 4))
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot_mo_levels(levels, unit = "Hartree")
#' @export
plot_mo_levels <- function(mf, n = 5, unit = c("eV", "Hartree"), labels = TRUE,
                           connect = TRUE,
                           interactive = getOption("Ouroboros.interactive", FALSE)) {
  .need_ggplot2()
  unit <- match.arg(unit)
  single <- is.data.frame(mf) || inherits(mf, "python.builtin.object") ||
    !is.null(mf$mo_energy) || !is.list(mf)
  runs <- if (single) list(mf) else mf
  if (is.null(names(runs))) names(runs) <- paste("result", seq_along(runs))
  x0 <- 0
  tabs <- list()
  for (k in names(runs)) {
    tab <- if (is.data.frame(runs[[k]])) runs[[k]] else mo_table(runs[[k]])
    kk <- suppressWarnings(as.integer(sub("^(HOMO|LUMO)[-+]?", "", tab$label)))
    kk[is.na(kk)] <- 0L
    tabs[[k]] <- tab[kk <= n, , drop = FALSE]
  }
  # several results, some unrestricted: alpha and beta panels, one column
  # per method in each
  by_spin <- !single && length(runs) > 1 && any(vapply(tabs, function(t) any(t$spin != "both"), NA))
  for (i in seq_along(tabs)) {
    k <- names(tabs)[i]
    tab <- tabs[[k]]
    if (by_spin) {
      if (all(tab$spin == "both")) {
        tab$occupation <- tab$occupation / 2
        tab <- rbind(transform(tab, spin = "alpha"), transform(tab, spin = "beta"))
      }
      tab$x <- i
      tab$column <- k
      tab$panel <- ifelse(tab$spin == "alpha", "\u03b1 spin", "\u03b2 spin")
    } else {
      spins <- if (all(tab$spin == "both")) "both" else c("alpha", "beta")
      tab$x <- x0 + match(tab$spin, spins)
      tab$column <- if (single) (if (length(spins) == 1) "" else tab$spin) else
        if (length(spins) == 1) k else paste(k, ifelse(tab$spin == "alpha", "\u03b1", "\u03b2"))
      tab$panel <- ""
      x0 <- x0 + length(spins)
    }
    tab$result <- k
    tabs[[k]] <- tab
  }
  tab <- do.call(rbind, tabs)
  tab$y <- if (unit == "eV") tab$energy_ev else tab$energy
  tab$state <- ifelse(tab$occupation > 0, "occupied", "virtual")
  tab$text <- sprintf("%s%s%s<br>%s = %.4f Eh (%.2f eV)", tab$column,
                      ifelse(tab$column == "", "", " "),
                      ifelse(tab$panel == "", "", ifelse(tab$spin == "alpha", "\u03b1", "\u03b2")),
                      tab$label, tab$energy, tab$energy_ev)
  breaks <- tapply(tab$x, tab$column, `[`, 1)
  breaks <- sort(breaks)
  p <- ggplot2::ggplot(tab)
  if (!single && connect && length(runs) > 1) {
    seg <- do.call(rbind, lapply(seq_len(length(runs) - 1), function(r) {
      m <- merge(tabs[[r]], tabs[[r + 1]], by = c("label", "spin", "panel"))
      if (!nrow(m)) return(NULL)
      ya <- if (unit == "eV") m$energy_ev.x else m$energy.x
      yb <- if (unit == "eV") m$energy_ev.y else m$energy.y
      data.frame(x = m$x.x + 0.3, xend = m$x.y - 0.3, y = ya, yend = yb, panel = m$panel)
    }))
    if (!is.null(seg) && nrow(seg))
      p <- p + ggplot2::geom_segment(data = seg, ggplot2::aes(x = .data$x, xend = .data$xend,
                                                             y = .data$y, yend = .data$yend),
                                     colour = "grey70", linetype = "dashed", linewidth = 0.3)
  }
  p <- p + suppressWarnings(
    ggplot2::geom_segment(ggplot2::aes(x = .data$x - 0.3, xend = .data$x + 0.3,
                                       y = .data$y, yend = .data$y,
                                       colour = .data$state, text = .data$text),
                          linewidth = 1)) +
    ggplot2::scale_colour_manual(values = c(occupied = "#2166ac", virtual = "grey55"),
                                 name = NULL) +
    ggplot2::scale_x_continuous(breaks = unname(breaks), labels = names(breaks),
                                limits = c(0.4, max(tab$x) + 0.9)) +
    ggplot2::labs(x = NULL, y = paste0("Orbital energy (", unit, ")")) +
    ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank())
  if (by_spin) p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$panel), nrow = 1)
  if (labels) {
    lab <- if (single) tab else tab[tab$result == names(runs)[length(runs)], ]
    gap <- 0.045 * diff(range(tab$y))
    lab$y_label <- lab$y
    for (xi in unique(paste(lab$panel, lab$x))) {
      sel <- paste(lab$panel, lab$x) == xi
      lab$y_label[sel] <- .spread_labels(lab$y[sel], gap)
    }
    p <- p + ggplot2::geom_text(data = lab, ggplot2::aes(x = .data$x + 0.35, y = .data$y_label,
                                                         label = .data$label),
                                hjust = 0, size = 3)
  }
  .interactive_plot(p, interactive)
}

# Label positions at least `gap` apart, as close to `y` as possible (order kept)
.spread_labels <- function(y, gap) {
  if (length(y) < 2 || !is.finite(gap) || gap <= 0) return(y)
  o <- order(round(y, 6))      # degenerate levels keep their given order
  v <- y[o]
  # merge clusters of labels that are too close and centre each on its levels
  groups <- as.list(seq_along(v))
  repeat {
    pos <- unlist(lapply(groups, function(g) mean(v[g]) + (seq_along(g) - (length(g) + 1) / 2) * gap))
    clash <- which(diff(pos) < gap - 1e-12)
    if (!length(clash)) break
    cum <- cumsum(lengths(groups))
    k <- findInterval(clash[1], cum, left.open = TRUE) + 1
    groups[[k]] <- c(groups[[k]], groups[[k + 1]])
    groups[[k + 1]] <- NULL
  }
  out <- numeric(length(y))
  out[o] <- pos
  out
}

#' SCF convergence plot
#'
#' @param history A [scf_history()] data frame.
#' @return A ggplot object: `|delta E|` and the orbital gradient norm per
#'   cycle on a log scale.
#' @export
plot_scf_history <- function(history) {
  .need_ggplot2()
  d <- rbind(data.frame(cycle = history$cycle, value = abs(history$delta_e),
                        quantity = "|delta E| (Hartree)"),
             data.frame(cycle = history$cycle, value = history$norm_gorb,
                        quantity = "orbital gradient norm"))
  d <- d[is.finite(d$value) & d$value > 0, ]
  ggplot2::ggplot(d, ggplot2::aes(.data$cycle, .data$value, colour = .data$quantity)) +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::scale_y_log10() +
    ggplot2::labs(x = "SCF cycle", y = NULL, colour = NULL) +
    ggplot2::theme_minimal()
}

#' Electronic absorption spectrum from TDDFT/TDA
#'
#' `td_spectrum()` takes the excitation energies (`td$e`) and oscillator
#' strengths (`td$oscillator_strength()`) of a converged PySCF `tdscf` or
#' `tddft` object and broadens them with Gaussians. `plot_spectrum()` draws
#' the spectrum with the sticks; given a named list of spectra (for example
#' one per method) it draws them in one plot in different colours.
#'
#' @param td A converged PySCF TDA/TDHF/TDDFT object, or a data frame with
#'   `energy` (Hartree), `f` (oscillator strength) and optionally `label`
#'   (e.g. the symmetry and character of each state, shown in the hover
#'   text).
#' @param fwhm Full width at half maximum of the Gaussians, in eV.
#' @param unit `"eV"`, `"nm"` or `"Eh"` for the x axis.
#' @param npoints Number of points of the broadened spectrum.
#' @param range Energy range in eV; by default the transitions +- 3 fwhm.
#' @param spectrum A `td_spectrum`, or a named list of them.
#' @param colors Named colours for a list of spectra (default: a palette).
#' @param reference Reference transition energies drawn as vertical lines:
#'   a numeric vector (in the unit of the plot), or a data frame with
#'   `value`, `label` and optionally `linetype` (default `"dashed"`).
#'   Labels are written along the lines at the top of the plot.
#' @param states Optional states without intensities (e.g. EOM-CCSD), drawn
#'   as short ticks below the axis: a data frame with `value` (in the unit of
#'   the plot) and optionally `label` and `series` (the legend entry,
#'   default `"states"`).
#' @param bands Optional shaded ranges, e.g. observed absorption bands: a
#'   data frame with `from`, `to` (in the unit of the plot) and optionally
#'   `label` (written at the top) and `fill`.
#' @param wavelength_axis With an energy axis, also show the wavelength (nm)
#'   on a top axis.
#' @param unit Unit of the x axis: `"eV"`, `"Eh"` or `"nm"`; default the
#'   unit given to `td_spectrum()`.
#' @param interactive Return an interactive 'plotly' version with hover
#'   texts; default `getOption("Ouroboros.interactive", FALSE)`.
#' @return `td_spectrum()`: a list of class `td_spectrum` with `sticks`
#'   (`state`, `energy` in Hartree, `energy_ev`, `wavelength_nm`, `f`) and
#'   `spectrum` (`energy_ev`, `wavelength_nm`, `intensity`, the sum of
#'   Gaussians with height `f`). `plot_spectrum()`: a ggplot object (or a
#'   plotly object with `interactive = TRUE`).
#' @export
td_spectrum <- function(td, fwhm = 0.3, unit = c("eV", "nm", "Eh"), npoints = 1000,
                        range = NULL) {
  unit <- match.arg(unit)
  if (is.data.frame(td)) {
    e <- td$energy
    f <- td$f
  } else {
    e <- as.vector(td$e)
    f <- as.vector(td$oscillator_strength())
  }
  ev <- e * .HARTREE2EV
  hc <- 1239.84198  # eV nm
  sticks <- data.frame(state = seq_along(e), energy = e, energy_ev = ev,
                       wavelength_nm = hc / ev, f = f)
  if (is.data.frame(td) && !is.null(td$label)) sticks$label <- as.character(td$label)
  if (is.null(range)) range <- c(max(0.1, min(ev) - 3 * fwhm), max(ev) + 3 * fwhm)
  grid <- seq(range[1], range[2], length.out = npoints)
  sigma <- fwhm / (2 * sqrt(2 * log(2)))
  intensity <- vapply(grid, function(x) sum(f * exp(-(x - ev)^2 / (2 * sigma^2))), 0)
  structure(list(sticks = sticks,
                 spectrum = data.frame(energy_ev = grid, wavelength_nm = hc / grid,
                                       energy = grid / .HARTREE2EV, intensity = intensity),
                 fwhm = fwhm, unit = unit),
            class = "td_spectrum")
}

#' @rdname td_spectrum
#' @export
plot_spectrum <- function(spectrum, colors = NULL, reference = NULL, states = NULL,
                          bands = NULL, wavelength_axis = FALSE, unit = NULL,
                          interactive = getOption("Ouroboros.interactive", FALSE)) {
  .need_ggplot2()
  single <- inherits(spectrum, "td_spectrum")
  specs <- if (single) list(spectrum) else spectrum
  if (!all(vapply(specs, inherits, NA, "td_spectrum"))) {
    stop("plot_spectrum: give a td_spectrum or a list of them.", call. = FALSE)
  }
  if (is.null(names(specs))) names(specs) <- if (single) "" else paste("spectrum", seq_along(specs))
  unit <- unit %||% specs[[1]]$unit
  unit <- match.arg(unit, c("eV", "nm", "Eh"))
  xs <- switch(unit, eV = "energy_ev", nm = "wavelength_nm", Eh = "energy")
  xlab <- switch(unit, eV = "Excitation energy (eV)", nm = "Wavelength (nm)",
                 Eh = "Excitation energy (Eh)")
  for (k in seq_along(specs)) if (is.null(specs[[k]]$spectrum$energy))
    specs[[k]]$spectrum$energy <- specs[[k]]$spectrum$energy_ev / .HARTREE2EV
  lab <- factor(names(specs), levels = names(specs))
  # sticks only within the energy range of the broadened spectrum
  sticks <- do.call(rbind, Map(function(sp, nm) {
    r <- range(sp$spectrum$energy_ev)
    st <- sp$sticks[sp$sticks$energy_ev >= r[1] & sp$sticks$energy_ev <= r[2], , drop = FALSE]
    cbind(st, series = rep(nm, nrow(st)))
  }, specs, lab))
  curve <- do.call(rbind, Map(function(sp, nm) cbind(sp$spectrum, series = nm), specs, lab))
  sticks$text <- sprintf("%s%sstate %d%s<br>%.4f Eh, %.3f eV (%.1f nm)<br>f = %.4f",
                         sticks$series, ifelse(sticks$series == "", "", " "), sticks$state,
                         if (is.null(sticks$label)) "" else
                           ifelse(is.na(sticks$label), "", paste0(" ", sticks$label)),
                         sticks$energy, sticks$energy_ev, sticks$wavelength_nm, sticks$f)
  y_top <- max(c(curve$intensity, sticks$f), na.rm = TRUE)
  p <- ggplot2::ggplot()
  if (!is.null(bands)) {
    bd <- as.data.frame(bands)
    if (is.null(bd$label)) bd$label <- ""
    if (is.null(bd$fill)) bd$fill <- "grey60"
    bd$text <- bd$label
    p <- p + suppressWarnings(ggplot2::geom_rect(
      data = bd, ggplot2::aes(xmin = .data$from, xmax = .data$to, ymin = -Inf, ymax = Inf,
                              text = .data$text, fill = I(.data$fill)),
      alpha = 0.18, inherit.aes = FALSE))
    lb <- bd[nzchar(bd$label), , drop = FALSE]
    if (nrow(lb)) p <- p + ggplot2::geom_text(
      data = lb, ggplot2::aes(x = (.data$from + .data$to) / 2, y = 1.22 * y_top,
                              label = .data$label),
      inherit.aes = FALSE, size = 2.8, colour = "grey30")
  }
  if (!is.null(reference)) {
    ref <- if (is.data.frame(reference)) reference else
      data.frame(value = reference, label = names(reference) %||% "")
    if (is.null(ref$label)) ref$label <- ""
    if (is.null(ref$linetype)) ref$linetype <- "dashed"
    ref$text <- ref$label
    p <- p + suppressWarnings(ggplot2::geom_vline(
      data = ref, ggplot2::aes(xintercept = .data$value, text = .data$text,
                               linetype = I(.data$linetype)),
      colour = "grey55", linewidth = 0.4))
    lr <- ref[nzchar(ref$label), , drop = FALSE]
    if (nrow(lr)) p <- p + ggplot2::geom_text(
      data = lr, ggplot2::aes(x = .data$value, y = 1.1 * y_top, label = .data$label),
      inherit.aes = FALSE, angle = 90, hjust = 1, vjust = -0.4, size = 2.6, colour = "grey30")
  }
  if (!is.null(states)) {
    st <- as.data.frame(states)
    if (is.null(st$label)) st$label <- ""
    if (is.null(st$series)) st$series <- "states"
    st$text <- sprintf("%s %s<br>%s", st$series, st$label, signif(st$value, 5))
    p <- p + suppressWarnings(ggplot2::geom_segment(
      data = st, ggplot2::aes(x = .data$value, xend = .data$value, y = -0.06 * y_top,
                              yend = -0.01 * y_top, colour = .data$series, text = .data$text),
      linewidth = 1, inherit.aes = FALSE))
  }
  if (single) {
    p <- p + suppressWarnings(ggplot2::geom_segment(
      data = sticks, ggplot2::aes(x = .data[[xs]], xend = .data[[xs]], y = 0, yend = .data$f,
                                  text = .data$text), colour = "grey40")) +
      ggplot2::geom_line(data = curve, ggplot2::aes(x = .data[[xs]], y = .data$intensity),
                         colour = "#2166ac", linewidth = 0.8)
  } else {
    p <- p + suppressWarnings(ggplot2::geom_segment(
      data = sticks, ggplot2::aes(x = .data[[xs]], xend = .data[[xs]], y = 0, yend = .data$f,
                                  colour = .data$series, text = .data$text), alpha = 0.6)) +
      ggplot2::geom_line(data = curve, ggplot2::aes(x = .data[[xs]], y = .data$intensity,
                                                    colour = .data$series), linewidth = 0.8)
    if (!is.null(colors)) {
      extra <- setdiff(unique(as.character(states$series %||%
                                             if (!is.null(states)) "states")), names(colors))
      p <- p + ggplot2::scale_colour_manual(values = c(colors, stats::setNames(
        rep("black", length(extra)), extra)), name = NULL)
    } else p <- p + ggplot2::labs(colour = NULL)
  }
  p <- p + ggplot2::labs(x = xlab, y = "Oscillator strength") + ggplot2::theme_minimal()
  hc <- 1239.84198                                       # eV nm
  to_nm <- switch(unit, eV = function(e) hc / e, Eh = function(e) hc / (e * .HARTREE2EV),
                  nm = NULL)
  xr <- range(curve[[xs]], na.rm = TRUE)
  nm_ticks <- if (!is.null(to_nm)) {
    t <- pretty(sort(to_nm(xr)), n = 8)
    t[t > 0 & to_nm(xr[2]) <= t & t <= to_nm(xr[1])]
  }
  from_nm <- switch(unit, eV = function(l) hc / l, Eh = function(l) hc / l / .HARTREE2EV,
                    nm = NULL)
  if (isTRUE(wavelength_axis) && !is.null(to_nm) && !isTRUE(interactive)) {
    p <- p + ggplot2::scale_x_continuous(sec.axis = ggplot2::sec_axis(
      to_nm, name = "Wavelength (nm)", breaks = nm_ticks))
  }
  w <- .interactive_plot(p, interactive)
  if (isTRUE(wavelength_axis) && !is.null(to_nm) && isTRUE(interactive)) {
    # plotly has no secondary axes from ggplot2: an invisible trace on a top
    # axis that overlays the energy axis, with wavelength tick labels
    w <- plotly::add_trace(w, x = xr, y = c(0, 0), xaxis = "x2", type = "scatter",
                           mode = "lines", line = list(width = 0), showlegend = FALSE,
                           hoverinfo = "none", inherit = FALSE)
    w <- plotly::layout(w, xaxis2 = list(title = "Wavelength (nm)", overlaying = "x",
                                         side = "top", range = xr, showgrid = FALSE,
                                         zeroline = FALSE, tickvals = from_nm(nm_ticks),
                                         ticktext = nm_ticks),
                        xaxis = list(range = xr), margin = list(t = 60))
  }
  w
}

#' @export
print.td_spectrum <- function(x, ...) {
  cat("<td_spectrum> ", nrow(x$sticks), " states, FWHM ", x$fwhm, " eV\n", sep = "")
  print(utils::head(x$sticks, 10), row.names = FALSE, digits = 4)
  invisible(x)
}

.need_ggplot2 <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("this function needs the 'ggplot2' package.", call. = FALSE)
  }
}


#' Geometry optimisation history
#'
#' Plots the energy (relative to the lowest energy reached) and the norm of
#' the nuclear gradient per optimisation step on a log scale, for one or
#' several [geomopt_trajectory()] results.
#'
#' @param x A [geomopt_trajectory()] result, or a named list of them (e.g.
#'   one per optimiser) drawn in different colours.
#' @param reference Energy zero of the top panel: `"common"` (default), the
#'   lowest energy over all runs, to compare optimisers on the same energy
#'   surface; or `"each"`, each run's own lowest energy, to compare runs of
#'   different methods, whose total energies differ.
#' @param interactive Return an interactive 'plotly' version with hover
#'   texts; default `getOption("Ouroboros.interactive", FALSE)`.
#' @return A ggplot object (or a plotly object with `interactive = TRUE`).
#' @seealso [geomopt_trajectory()], [plot_scf_history()].
#' @examples
#' run <- list(energy = c(-76.0, -76.05, -76.0577, -76.05777),
#'             gradient = c(0.2, 0.05, 0.004, 0.0002))
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot_geomopt_history(run)
#' @export
plot_geomopt_history <- function(x, reference = c("common", "each"),
                                 interactive = getOption("Ouroboros.interactive", FALSE)) {
  .need_ggplot2()
  reference <- match.arg(reference)
  runs <- if (!is.null(x$energy)) list(x) else x
  if (is.null(names(runs))) names(runs) <- vapply(seq_along(runs), function(i)
    runs[[i]]$solver %||% paste("run", i), "")
  e_min <- min(unlist(lapply(runs, function(r) r$energy)))
  d <- do.call(rbind, lapply(names(runs), function(k) {
    r <- runs[[k]]
    n <- length(r$energy)
    if (reference == "each") e_min <- min(r$energy)
    g <- r$gradient %||% rep(NA_real_, n)
    rbind(data.frame(run = k, step = seq_len(n), quantity = "E - E(min) (Hartree)",
                     value = pmax(r$energy - e_min, 1e-10),
                     text = sprintf("%s step %d<br>E = %.8f Eh", k, seq_len(n), r$energy)),
          data.frame(run = k, step = seq_len(n), quantity = "gradient norm (Hartree/Bohr)",
                     value = g, text = sprintf("%s step %d<br>|gradient| = %.2e", k, seq_len(n), g)))
  }))
  d <- d[is.finite(d$value) & d$value > 0, ]
  p <- suppressWarnings(
    ggplot2::ggplot(d, ggplot2::aes(.data$step, .data$value, colour = .data$run,
                                    text = .data$text)) +
      ggplot2::geom_line(ggplot2::aes(group = .data$run)) +
      ggplot2::geom_point(size = 1.8)) +
    ggplot2::facet_wrap(~quantity, ncol = 1, scales = "free_y") +
    ggplot2::scale_y_log10() +
    ggplot2::labs(x = "optimisation step", y = NULL, colour = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = if (length(runs) > 1) "bottom" else "none",
                   panel.grid.minor = ggplot2::element_blank())
  .interactive_plot(p, interactive)
}

# The ggplot, or with interactive = TRUE its plotly version (hover texts from
# the `text` aesthetic)
#
# ggplotly() puts a ggplot legend with legend.position = "bottom" at a fixed
# paper position (y = -0.15) where it overlaps the x-axis title, so such a
# legend is moved to the right of the plotting area (vertical), where it
# cannot collide with axis titles, tick labels or facet strips.
.interactive_plot <- function(p, interactive) {
  if (!isTRUE(interactive)) return(p)
  if (!requireNamespace("plotly", quietly = TRUE)) {
    stop("interactive = TRUE needs the 'plotly' package.", call. = FALSE)
  }
  pos <- p$theme$legend.position
  w <- plotly::ggplotly(p, tooltip = "text")
  if (identical(pos, "bottom") || identical(pos, "top")) {
    w <- plotly::layout(w, legend = list(orientation = "v", x = 1.02, xanchor = "left",
                                         y = 1, yanchor = "top"))
  }
  w
}
