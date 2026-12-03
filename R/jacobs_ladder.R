# Jacob's ladder of density functionals (Perdew and Schmidt, 2001) as a
# diagram: each rung is a band of the ladder holding its name, the ingredient
# it adds on the left and example functionals on the right.

# The rungs, bottom to top
.jacobs_ladder_rungs <- data.frame(
  rung = c("LDA", "GGA", "meta-GGA", "hybrid", "double hybrid"),
  adds = c("density \u03c1", "+ gradient \u2207\u03c1", "+ kinetic energy\ndensity \u03c4",
           "+ exact exchange\n(occupied orbitals)", "+ unoccupied\norbitals"),
  about = c("local density approximation: the exchange-correlation energy of the uniform electron gas at the local density",
            "generalised gradient approximation: also the density gradient",
            "also the orbital kinetic energy density \u03c4 = \u00bd \u03a3 |\u2207\u03c6\u1d62|\u00b2",
            "a fraction of exact (HF) exchange from the occupied orbitals",
            "also the unoccupied orbitals: an MP2-like or RPA correlation term"),
  stringsAsFactors = FALSE)

# Example functionals; xc is the PySCF xc string
.jacobs_ladder_functionals <- data.frame(
  name = c("SVWN", "PW92", "PBE", "BLYP", "TPSS", "SCAN", "r\u00b2SCAN",
           "B3LYP", "PBE0", "CAM-B3LYP", "\u03c9B97X", "B2PLYP", "RPA", "HF"),
  rung = c("LDA", "LDA", "GGA", "GGA", "meta-GGA", "meta-GGA", "meta-GGA",
           "hybrid", "hybrid", "hybrid", "hybrid", "double hybrid", "double hybrid", "hybrid"),
  year = c(1980, 1992, 1996, 1988, 2003, 2015, 2020, 1994, 1999, 2004, 2008, 2006, 1977, 1930),
  xc = c("svwn", "lda,pw", "pbe", "blyp", "tpss", "scan", "r2scan", "b3lyp", "pbe0",
         "camb3lyp", "wb97x", "0.53*HF + 0.47*B88, 0.73*LYP, then 0.27 \u00d7 MP2",
         "pyscf.gw.rpa on Kohn-Sham orbitals", "scf_RHF() / scf_UHF()"),
  exact_exchange = c("0", "0", "0", "0", "0", "0", "0", "20 %", "25 %",
                     "19 % short range, 65 % long range", "16 % short range, 100 % long range",
                     "53 %", "100 %", "100 %"),
  kind = c("uniform electron gas", "uniform electron gas", "non-empirical", "empirical",
           "non-empirical", "non-empirical", "non-empirical", "empirical", "non-empirical",
           "empirical, range-separated", "empirical, range-separated", "empirical",
           "non-empirical", "no correlation"),
  stringsAsFactors = FALSE)

#' Jacob's ladder of density functionals
#'
#' Draws Perdew's "Jacob's ladder" (2001): five rungs (LDA, GGA, meta-GGA,
#' hybrid, double hybrid), each a band of the ladder with the ingredient it
#' adds to the exchange-correlation energy on the left and example
#' functionals on the right. Functionals named in `colours` are marked
#' with a dot of their colour and bold text (for example the methods of a
#' page, in the colours of its other figures); the rest are grey.
#'
#' @param colours Named vector of colours; names are functionals as in
#'   the diagram ("SVWN", "PW92", "PBE", "BLYP", "TPSS", "SCAN",
#'   "r2SCAN", "B3LYP", "PBE0", "CAM-B3LYP", "wB97X", "B2PLYP", "RPA",
#'   "HF"); other names are ignored. r2SCAN and wB97X are drawn with a
#'   superscript 2 and a Greek omega; those spellings are accepted as names
#'   too. `NULL` marks none.
#' @param per_line Number of functional names per line in a band.
#' @param hf Show Hartree-Fock (exact exchange alone) in the hybrid band.
#' @param interactive Return an interactive 'plotly' version in which
#'   hovering over a functional shows its year, PySCF `xc` string and
#'   fraction of exact exchange; default
#'   `getOption("Ouroboros.interactive", FALSE)`.
#' @return A ggplot object (or a plotly object with `interactive = TRUE`).
#'   Attribute `"size"` gives the width and height (inches) at which the
#'   text sizes and spacing were laid out; use it as the figure size.
#' @examples
#' p <- plot_jacobs_ladder(c(PBE = "#1f78b4", B3LYP = "#e31a1c"))
#' attr(p, "size")
#' @export
plot_jacobs_ladder <- function(colours = NULL, per_line = 2, hf = TRUE,
                               interactive = getOption("Ouroboros.interactive", FALSE)) {
  L <- .jacobs_ladder_layout(colours, per_line, hf)
  if (isTRUE(interactive)) {
    if (!requireNamespace("plotly", quietly = TRUE)) {
      stop("interactive = TRUE needs the 'plotly' package.", call. = FALSE)
    }
    w <- .jacobs_ladder_plotly(L)
  } else {
    w <- .jacobs_ladder_ggplot(L)
  }
  attr(w, "size") <- c(width = L$width, height = L$height)
  w
}

# Positions in data units: the ladder spans x = 0..1.2, rung k is the band
# y = k-1..k. Text widths are measured with the graphics device so that the
# gaps between names are even.
.jacobs_ladder_layout <- function(colours, per_line, hf) {
  stopifnot(per_line >= 1)
  rungs <- .jacobs_ladder_rungs
  rungs$y <- seq_len(nrow(rungs)) - 0.5
  rungs$fill <- grDevices::colorRampPalette(c("#f2f5f9", "#c9d6e6"))(nrow(rungs))
  fun <- .jacobs_ladder_functionals
  if (!hf) fun <- fun[fun$name != "HF", ]
  # ASCII spellings of the names drawn with a superscript or Greek letter
  if (!is.null(colours)) {
    nm <- names(colours)
    nm[nm == "r2SCAN"] <- "r\u00b2SCAN"
    nm[nm == "wB97X"] <- "\u03c9B97X"
    names(colours) <- nm
  }
  marked <- fun$name %in% names(colours)
  fun$dot <- ifelse(marked, unname(colours[fun$name]), NA_character_)
  fun$colour <- ifelse(marked, "grey10", "#8c8c8c")
  fun$bold <- marked
  fun$label <- ifelse(fun$name == "HF", "HF: exact exchange only", fun$name)
  fun$pt <- ifelse(fun$name == "HF", 7.5, 8.5)

  upi <- 0.764          # data units per inch
  dot_gap <- 0.13       # from the dot to the name
  x_right <- 1.38       # first name
  line_gap <- 0.27      # between lines in a band
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  # The pdf device's Latin-1 encoding has no omega: measure the label with
  # ASCII stand-ins of about the same width (the plot still draws the glyphs)
  text_w <- function(s, bold, pt) {
    s <- chartr("\u03c9\u00b2", "w2", s)
    s <- iconv(s, "UTF-8", "ASCII", sub = "o")
    graphics::par(ps = pt)
    graphics::strwidth(s, units = "inches", font = if (bold) 2 else 1)
  }
  rows <- list()
  for (k in seq_len(nrow(rungs))) {
    f <- fun[fun$rung == rungs$rung[k], ]
    if (!nrow(f)) next
    is_hf <- f$name == "HF"
    lines <- split(which(!is_hf), ceiling(seq_len(sum(!is_hf)) / per_line))
    if (any(is_hf)) lines <- c(lines, list(which(is_hf)))
    n <- length(lines)
    for (j in seq_len(n)) {
      g <- f[lines[[j]], ]
      has_dot <- !is.na(g$dot)
      width <- mapply(text_w, g$label, g$bold, g$pt) * upi + 0.12 + ifelse(has_dot, dot_gap, 0)
      x0 <- x_right + c(0, cumsum(width[-nrow(g)]))
      g$x_dot <- x0 + 0.04
      g$x <- x0 + ifelse(has_dot, dot_gap, 0)
      g$x_end <- x0 + width - 0.12
      g$y <- rungs$y[k] + ((n + 1) / 2 - j) * line_gap
      rows[[length(rows) + 1]] <- g
    }
  }
  lab <- do.call(rbind, rows)
  x_lim <- c(-1.38, max(lab$x_end) + 0.08)
  list(rungs = rungs, lab = lab, x_lim = x_lim, y_lim = c(-0.6, 5.6),
       width = diff(x_lim) / upi, height = 3.6)
}

.jacobs_ladder_ggplot <- function(L) {
  slate <- "#34495e"
  pt <- 1 / ggplot2::.pt
  rungs <- L$rungs
  lab <- L$lab
  lab$size <- lab$pt * pt
  dots <- lab[!is.na(lab$dot), ]
  ends <- data.frame(y = c(-0.38, 5.38),
                     label = c("Hartree world: no exchange or correlation",
                               "the exact functional (chemical accuracy)"))
  ggplot2::ggplot() +
    ggplot2::geom_rect(data = rungs, ggplot2::aes(xmin = 0, xmax = 1.2, ymin = .data$y - 0.5,
                                                  ymax = .data$y + 0.5, fill = I(.data$fill))) +
    ggplot2::annotate("segment", x = c(0, 1.2), xend = c(0, 1.2), y = -0.12, yend = 5.12,
                      linewidth = 1.2, colour = slate, lineend = "round") +
    ggplot2::annotate("segment", x = 0, xend = 1.2, y = 0:5, yend = 0:5,
                      linewidth = 0.8, colour = slate) +
    ggplot2::geom_text(data = rungs, ggplot2::aes(x = 0.6, y = .data$y, label = .data$rung),
                       size = 8.5 * pt, fontface = "bold", colour = slate) +
    ggplot2::geom_text(data = rungs, ggplot2::aes(x = -0.1, y = .data$y, label = .data$adds),
                       hjust = 1, size = 7.5 * pt, lineheight = 0.9, colour = "grey20") +
    ggplot2::geom_point(data = dots, ggplot2::aes(x = .data$x_dot, y = .data$y,
                                                  colour = I(.data$dot)), size = 2.6) +
    ggplot2::geom_text(data = lab, ggplot2::aes(x = .data$x, y = .data$y, label = .data$label,
                                                colour = I(.data$colour),
                                                fontface = ifelse(.data$bold, "bold", "plain"),
                                                size = I(.data$size)), hjust = 0) +
    ggplot2::geom_text(data = ends, ggplot2::aes(x = 0.6, y = .data$y, label = .data$label),
                       size = 7 * pt, colour = slate, fontface = "italic") +
    ggplot2::annotate("segment", x = -1.12, xend = -1.12, y = 0.1, yend = 4.9,
                      arrow = grid::arrow(length = grid::unit(2.2, "mm"), type = "closed"),
                      linewidth = 0.6, colour = slate) +
    ggplot2::annotate("text", x = -1.25, y = 2.5, angle = 90, size = 7 * pt, colour = slate,
                      label = "more ingredients: usually more accurate, and more costly") +
    ggplot2::scale_x_continuous(limits = L$x_lim, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = L$y_lim, expand = c(0, 0)) +
    ggplot2::theme_void()
}

# Native plotly version (ggplotly drops arrows and font faces): shapes for
# the bands and the ladder, annotations for the text, hover texts on the
# functional names and the rung names. Sizes in px at 96 px per inch.
.jacobs_ladder_plotly <- function(L) {
  slate <- "#34495e"
  px <- 96 / 72                            # px per pt
  rungs <- L$rungs
  lab <- L$lab
  shapes <- c(
    lapply(seq_len(nrow(rungs)), function(k) list(
      type = "rect", x0 = 0, x1 = 1.2, y0 = rungs$y[k] - 0.5, y1 = rungs$y[k] + 0.5,
      fillcolor = rungs$fill[k], line = list(width = 0), layer = "below")),
    lapply(c(0, 1.2), function(x) list(type = "line", x0 = x, x1 = x, y0 = -0.12, y1 = 5.12,
                                       line = list(color = slate, width = 1.2 * px * 1.9))),
    lapply(0:5, function(y) list(type = "line", x0 = 0, x1 = 1.2, y0 = y, y1 = y,
                                 line = list(color = slate, width = 0.8 * px * 1.9))))
  font <- function(pt, colour = slate) list(size = pt * px, color = colour)
  hover <- sprintf("<b>%s</b> (%s, %d)<br>PySCF: %s<br>exact exchange: %s<br>%s",
                   lab$name, lab$rung, lab$year, lab$xc, lab$exact_exchange, lab$kind)
  ann <- c(
    lapply(seq_len(nrow(rungs)), function(k) list(
      x = 0.6, y = rungs$y[k], text = paste0("<b>", rungs$rung[k], "</b>"),
      font = font(8.5), hovertext = rungs$about[k])),
    lapply(seq_len(nrow(rungs)), function(k) list(
      x = -0.1, y = rungs$y[k], text = gsub("\n", "<br>", rungs$adds[k]), xanchor = "right",
      align = "right", font = font(7.5, "#333333"))),
    lapply(seq_len(nrow(lab)), function(i) list(
      x = lab$x[i], y = lab$y[i], xanchor = "left", hovertext = hover[i],
      text = if (lab$bold[i]) paste0("<b>", lab$label[i], "</b>") else lab$label[i],
      font = font(lab$pt[i], if (lab$bold[i]) "#1a1a1a" else "#8c8c8c"))),
    list(list(x = 0.6, y = -0.38, text = "<i>Hartree world: no exchange or correlation</i>",
              font = font(7)),
         list(x = 0.6, y = 5.38, text = "<i>the exact functional (chemical accuracy)</i>",
              font = font(7)),
         list(x = -1.12, y = 4.9, ax = -1.12, ay = 0.1, axref = "x", ayref = "y", text = "",
              showarrow = TRUE, arrowhead = 2, arrowsize = 1, arrowwidth = 0.6 * px * 1.9,
              arrowcolor = slate),
         list(x = -1.25, y = 2.5, textangle = -90, font = font(7),
              text = "more ingredients: usually more accurate, and more costly")))
  ann <- lapply(ann, function(a) {
    if (is.null(a$showarrow)) a$showarrow <- FALSE
    a
  })
  dots <- lab[!is.na(lab$dot), ]
  axis <- function(lim) list(range = lim, visible = FALSE, fixedrange = TRUE)
  w <- plotly::plot_ly(width = round(L$width * 96), height = round(L$height * 96))
  if (nrow(dots)) {
    w <- plotly::add_markers(w, x = dots$x_dot, y = dots$y, text = hover[!is.na(lab$dot)],
                             hoverinfo = "text", marker = list(color = dots$dot, size = 2.6 * px * 2.2))
  }
  # keep this size also in knitr documents, which otherwise size the
  # widget as a figure: the text is in px and laid out for this size
  w$sizingPolicy$knitr$figure <- FALSE
  plotly::layout(w, shapes = shapes, annotations = ann, xaxis = axis(L$x_lim),
                 yaxis = axis(L$y_lim), showlegend = FALSE, hovermode = "closest",
                 margin = list(l = 0, r = 0, t = 0, b = 0),
                 paper_bgcolor = "white", plot_bgcolor = "white",
                 # the font the text widths were measured with
                 font = list(family = "Helvetica, Arial, sans-serif"))
}
