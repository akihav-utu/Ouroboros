#' Compare a property across methods
#'
#' A dot (or bar) chart of one or more properties per method, optionally
#' coloured by a second variable (basis set, molecule, ...) and with
#' reference values (experiment, exact, a high-level method) drawn as dashed
#' lines. Several properties go into panels with their own y scales.
#'
#' @param data A data frame in long format, one row per value.
#' @param x Column for the x axis (usually the method). Its order of
#'   appearance is kept unless it is a factor; a numeric column (e.g. a
#'   bond length) gives a continuous axis, so the function also draws
#'   curves of a property against a parameter for several methods.
#' @param y Column with the values.
#' @param colour Optional column for colour (and lines joining the points of
#'   one colour).
#' @param panel Optional column for panels (`facet_wrap`, free y scales).
#' @param reference Reference value(s): a number, or a data frame with
#'   columns `value`, optionally `label` and the `panel` column (one line
#'   per panel).
#' @param type `"point"` or `"bar"`.
#' @param lines Join the points of one colour by lines (default: when
#'   `colour` is given and `type = "point"`). A character vector of
#'   `colour` values draws those series as lines without points and the
#'   others as points only (e.g. an exact curve and approximate values).
#' @param colors Optional named vector of colours for the `colour` values
#'   (or, without `colour`, for the `x` values).
#' @param ylab,xlab Axis titles.
#' @param hover Optional character vector of further columns shown in the
#'   hover text.
#' @param digits Significant digits in the hover text.
#' @param ncol Number of panel columns.
#' @param scales Panel scales for `facet_wrap()`: `"free_y"` (default),
#'   `"fixed"` (the same y range in all panels, for direct comparison),
#'   `"free_x"` or `"free"`.
#' @param point_size Size of the points (0 for lines only).
#' @param y_log Logarithmic y axis (for errors spanning several orders of
#'   magnitude); rows with values <= 0 are dropped with a message.
#' @param x_angle Angle of the x tick labels in degrees. By default (`NULL`)
#'   category labels are turned by 45 degrees when they would crowd: when
#'   their characters, summed over the panels in a row, exceed about 40.
#' @param linetypes Optional named vector of line types (`"solid"`,
#'   `"dashed"`, `"dotted"`, ...) for the `colour` values, e.g. to tell a
#'   reference method or the unrestricted variant of a method apart.
#' @param x_log Logarithmic x axis (e.g. against the number of basis
#'   functions or the computation time); rows with x <= 0 are dropped with a
#'   message.
#' @param label Optional column with a text label for each point (e.g. the
#'   basis set), drawn to the right of the point. Labels of points that lie
#'   close together are spread apart vertically so that they do not overlap.
#' @param shape Optional column for the point symbols (e.g. the basis set,
#'   when `colour` is the method).
#' @param marks Optional data frame of single points to mark (e.g. a
#'   minimum, or an experimental value) with columns `x`, `y`, `label` and,
#'   with `panel`, the panel column; drawn as black crosses.
#' @param interactive Return an interactive 'plotly' version with hover
#'   texts; default `getOption("Ouroboros.interactive", FALSE)`.
#' @return A ggplot object (or a plotly object with `interactive = TRUE`).
#' @details Reference lines are drawn dashed; a reference given as a data
#'   frame may have a `linetype` column. When it has a `label` column, the
#'   label is written above the line at its left end.
#' @seealso [plot_scan()] for potential energy curves,
#'   [plot_energy_decomposition()].
#' @examples
#' d <- data.frame(method = c("HF", "PBE", "B3LYP"),
#'                 dipole_D = c(2.026, 1.869, 1.918))
#' if (requireNamespace("ggplot2", quietly = TRUE))
#'   plot_method_comparison(d, y = "dipole_D", reference = 1.855,
#'                          ylab = "dipole moment (D)")
#' @export
plot_method_comparison <- function(data, x = "method", y = "value", colour = NULL,
                                   panel = NULL, reference = NULL,
                                   type = c("point", "bar"), lines = NULL,
                                   colors = NULL, ylab = y, xlab = NULL, hover = NULL,
                                   digits = 6, ncol = NULL, scales = "free_y",
                                   point_size = 2.6, y_log = FALSE, x_angle = NULL,
                                   linetypes = NULL, x_log = FALSE, label = NULL,
                                   shape = NULL, marks = NULL,
                                   interactive = getOption("Ouroboros.interactive", FALSE)) {
  .need_ggplot2()
  type <- match.arg(type)
  need <- c(x, y, colour, panel, hover, label, shape)
  miss <- setdiff(need, names(data))
  if (length(miss)) stop("columns not in data: ", paste(miss, collapse = ", "), call. = FALSE)
  d <- as.data.frame(data)
  if (isTRUE(y_log)) {
    bad <- !is.finite(d[[y]]) | d[[y]] <= 0
    if (any(bad)) {
      message(sum(bad), " row(s) with ", y, " <= 0 dropped for the log axis.")
      d <- d[!bad, , drop = FALSE]
    }
  }
  if (isTRUE(x_log)) {
    bad <- !is.finite(d[[x]]) | d[[x]] <= 0
    if (any(bad)) {
      message(sum(bad), " row(s) with ", x, " <= 0 dropped for the log axis.")
      d <- d[!bad, , drop = FALSE]
    }
  }
  numeric_x <- is.numeric(d[[x]])
  if (!numeric_x && !is.factor(d[[x]])) d[[x]] <- factor(d[[x]], levels = unique(d[[x]]))
  if (numeric_x) d <- d[order(d[[x]]), , drop = FALSE]
  if (!is.null(colour) && !is.factor(d[[colour]]))
    d[[colour]] <- factor(d[[colour]], levels = unique(d[[colour]]))
  if (!is.null(panel) && !is.factor(d[[panel]]))
    d[[panel]] <- factor(d[[panel]], levels = unique(d[[panel]]))
  if (!is.null(shape) && !is.factor(d[[shape]]))
    d[[shape]] <- factor(d[[shape]], levels = unique(d[[shape]]))
  if (is.null(lines)) lines <- !is.null(colour) && type == "point"
  fmt <- function(v) if (is.numeric(v)) formatC(v, digits = digits, format = "fg") else as.character(v)
  txt <- paste0(if (numeric_x) paste0(x, " = ", fmt(d[[x]])) else d[[x]], if (!is.null(colour)) paste0(", ", d[[colour]]),
                "<br>", if (!is.null(panel)) paste0(d[[panel]], ": ") else paste0(y, " = "),
                fmt(d[[y]]))
  for (h in hover) txt <- paste0(txt, "<br>", h, " = ", fmt(d[[h]]))
  d$.text <- txt
  fill_by <- colour %||% x
  map <- ggplot2::aes(x = .data[[x]], y = .data[[y]], text = .data$.text)
  p <- ggplot2::ggplot(d, map)
  if (type == "bar") {
    p <- p + suppressWarnings(ggplot2::geom_col(
      ggplot2::aes(fill = .data[[fill_by]]),
      position = ggplot2::position_dodge(width = 0.8), width = 0.75))
    if (!is.null(colors)) p <- p + ggplot2::scale_fill_manual(values = colors)
  } else {
    line_set <- NULL
    if (is.character(lines)) {
      line_set <- lines
      lines <- TRUE
    }
    d_line <- if (is.null(line_set)) d else d[as.character(d[[fill_by]]) %in% line_set, , drop = FALSE]
    d_point <- if (is.null(line_set)) d else d[!as.character(d[[fill_by]]) %in% line_set, , drop = FALSE]
    if (lines) {
      line_aes <- if (is.null(linetypes))
        ggplot2::aes(colour = .data[[fill_by]], group = .data[[fill_by]])
      else ggplot2::aes(colour = .data[[fill_by]], group = .data[[fill_by]],
                        linetype = .data[[fill_by]])
      p <- p + ggplot2::geom_line(data = d_line, line_aes)
      if (!is.null(linetypes)) p <- p + ggplot2::scale_linetype_manual(values = linetypes)
    }
    if (point_size > 0 || !is.null(line_set)) {
      if (point_size <= 0) point_size <- 2
      pt_aes <- if (is.null(shape)) ggplot2::aes(colour = .data[[fill_by]])
                else ggplot2::aes(colour = .data[[fill_by]], shape = .data[[shape]])
      p <- p + suppressWarnings(ggplot2::geom_point(data = d_point, pt_aes, size = point_size))
    }
    if (!is.null(colors)) p <- p + ggplot2::scale_colour_manual(values = colors)
    if (!is.null(label)) {
      d$.label_y <- .label_positions(d[[x]], d[[y]], x_log = isTRUE(x_log),
                                   y_log = isTRUE(y_log), group = if (!is.null(panel)) d[[panel]])
      d$.label_x <- if (isTRUE(x_log)) d[[x]] * 1.06 else
        d[[x]] + 0.015 * diff(range(d[[x]], na.rm = TRUE))
      p <- p + ggplot2::geom_text(data = d, ggplot2::aes(x = .data$.label_x, y = .data$.label_y,
                                                         label = .data[[label]],
                                                         colour = .data[[fill_by]]),
                                  inherit.aes = FALSE, size = 2.6, hjust = 0,
                                  show.legend = FALSE)
    }
  }
  if (!is.null(reference)) {
    ref <- if (is.data.frame(reference)) reference else data.frame(value = reference)
    if (is.null(ref$label)) ref$label <- "reference"
    if (!is.null(panel) && !is.null(ref[[panel]]))
      ref[[panel]] <- factor(ref[[panel]], levels = levels(d[[panel]]))
    ref$.text <- sprintf("%s: %s", ref$label, fmt(ref$value))
    if (is.null(ref$linetype)) ref$linetype <- "dashed"
    p <- p + suppressWarnings(ggplot2::geom_hline(
      data = ref, ggplot2::aes(yintercept = .data$value, text = .data$.text,
                               linetype = I(.data$linetype)),
      colour = "grey20", linewidth = 0.4))
    shown <- ref[ref$label != "reference" & nzchar(ref$label), , drop = FALSE]
    if (nrow(shown) && numeric_x) {
      shown$.x <- min(d[[x]], na.rm = TRUE)
      p <- p + ggplot2::geom_text(data = shown, ggplot2::aes(x = .data$.x, y = .data$value,
                                                             label = .data$label),
                                  inherit.aes = FALSE, size = 2.6, hjust = 0, vjust = -0.4,
                                  colour = "grey20")
    }
  }
  if (!is.null(marks)) {
    mk <- as.data.frame(marks)
    if (is.null(mk$label)) mk$label <- ""
    if (!is.null(panel) && !is.null(mk[[panel]]))
      mk[[panel]] <- factor(mk[[panel]], levels = levels(d[[panel]]))
    mk$.text <- sprintf("%s<br>%s = %s, %s = %s", mk$label, x, fmt(mk$x), y, fmt(mk$y))
    p <- p + suppressWarnings(ggplot2::geom_point(
      data = mk, ggplot2::aes(x = .data$x, y = .data$y, text = .data$.text),
      inherit.aes = FALSE, shape = 4, size = 3, stroke = 1.1, colour = "black"))
  }
  if (isTRUE(y_log)) p <- p + ggplot2::scale_y_log10()
  if (isTRUE(x_log)) p <- p + ggplot2::scale_x_log10(
    expand = ggplot2::expansion(mult = c(0.04, if (is.null(label)) 0.04 else 0.2)))
  if (!is.null(panel)) p <- p + ggplot2::facet_wrap(ggplot2::vars(.data[[panel]]),
                                                    scales = scales, ncol = ncol)
  show_legend <- !is.null(colour) || (type == "bar" && FALSE)
  if (is.null(x_angle)) {
    per_row <- if (is.null(panel)) 1L else
      min(nlevels(droplevels(d[[panel]])), ncol %||% ceiling(sqrt(nlevels(droplevels(d[[panel]])))))
    crowded <- !numeric_x && sum(nchar(levels(droplevels(d[[x]])))) * per_row > 40
    x_angle <- if (crowded) 45 else 0
  }
  p <- p + ggplot2::labs(x = xlab, y = ylab, colour = NULL, fill = NULL, linetype = NULL,
                         shape = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = if (show_legend) "bottom" else "none",
                   panel.grid.minor = ggplot2::element_blank(),
                   axis.text.x = if (x_angle != 0)
                     ggplot2::element_text(angle = x_angle, hjust = 1, vjust = 1)
                   else ggplot2::element_text())
  .interactive_plot(p, interactive)
}

# Label positions: the y value of each point, spread apart (in log10 units
# on a log axis) where points with similar x crowd together, so that labels
# written to the right of the points do not overlap. Points are grouped by
# x (within dx of the axis range, or of a decade on a log axis) and, with
# `group`, by panel.
.label_positions <- function(x, y, x_log = FALSE, y_log = FALSE, group = NULL,
                           dx = NULL, gap = NULL) {
  lx <- if (x_log) log10(x) else x
  ly <- if (y_log) log10(y) else y
  if (is.null(dx)) dx <- if (x_log) 0.2 else 0.05 * diff(range(lx, na.rm = TRUE))
  if (is.null(group)) group <- rep(1L, length(x))
  out <- ly
  for (g in unique(group)) {
    ig <- which(group == g & is.finite(lx) & is.finite(ly))
    if (!length(ig)) next
    gp <- if (is.null(gap)) 0.045 * max(diff(range(ly[ig])), if (y_log) 1 else 1e-12) else gap
    o <- ig[order(lx[ig])]
    cl <- cumsum(c(TRUE, diff(lx[o]) > dx))
    for (k in unique(cl)) {
      i <- o[cl == k]
      i <- i[order(ly[i])]
      pos <- ly[i]
      for (j in seq_along(pos)[-1]) pos[j] <- max(pos[j], pos[j - 1] + gp)
      out[i] <- pos - (mean(pos) - mean(ly[i]))
    }
  }
  if (y_log) 10^out else out
}
