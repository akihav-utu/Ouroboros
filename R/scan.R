#' Potential energy curves of several methods
#'
#' Plots energies against a coordinate (e.g. a bond length) for several
#' methods, with an optional second panel of the difference to a reference
#' method, labelled horizontal lines (e.g. the dissociation limit) and the
#' minimum of each curve. The data are a scan in wide form: one column for
#' the coordinate and one column of energies per method, as built by
#' `rbind()` of one row per point. Built on [plot_method_comparison()].
#'
#' @param data A data frame with the coordinate and one column per method.
#' @param x Column of the coordinate.
#' @param methods Columns to draw (default: every numeric column except `x`).
#'   A named vector renames them in the legend (names are the labels).
#' @param reference Optional method (one of `methods`) for a second panel
#'   with the difference E - E(reference) of every method.
#' @param limits Optional named numeric vector of horizontal lines in the
#'   energy panel, e.g. `c("2 E(H)" = 2 * E_H)`.
#' @param minima Mark the minimum of each curve (from
#'   [diatomic_constants()]); `TRUE` for all methods or a vector of methods.
#' @param marks Optional further points to mark in the energy panel: a data
#'   frame with `x`, `y` and `label` (e.g. a minimum found with
#'   `optimize()`).
#' @param range,difference_range Optional y ranges of the two panels; points
#'   outside are left out (a curve that leaves the range is cut).
#' @param scale,unit Factor and unit of the difference panel (default mEh).
#' @param colors,linetypes Optional named colours and line types per method.
#' @param xlab,ylab Axis title of the coordinate, and title of the energy
#'   panel.
#' @param point_size Size of the points (default 0, lines only).
#' @param digits Significant digits in the hover text.
#' @param interactive Return an interactive 'plotly' version with hover
#'   texts; default `getOption("Ouroboros.interactive", FALSE)`.
#' @return A ggplot object (or a plotly object with `interactive = TRUE`).
#' @seealso [diatomic_constants()], [plot_method_comparison()].
#' @examples
#' R <- seq(0.5, 3, by = 0.1)
#' morse <- function(De, a, Re) De * (1 - exp(-a * (R - Re)))^2 - 1
#' scan <- data.frame(R = R, A = morse(0.17, 1.9, 0.74), B = morse(0.20, 1.7, 0.75))
#' if (requireNamespace("ggplot2", quietly = TRUE))
#'   plot_scan(scan, reference = "A", limits = c("dissociation" = -1 + 0.17),
#'             minima = TRUE, xlab = "R (Å)")
#' @export
plot_scan <- function(data, x = "R", methods = NULL, reference = NULL, limits = NULL,
                      minima = FALSE, marks = NULL, range = NULL, difference_range = NULL,
                      scale = 1000, unit = "mEh", colors = NULL, linetypes = NULL,
                      xlab = x, ylab = "E (Eh)", point_size = 0, digits = 8,
                      interactive = getOption("Ouroboros.interactive", FALSE)) {
  d <- as.data.frame(data)
  if (!x %in% names(d)) stop("plot_scan: column '", x, "' not in data.", call. = FALSE)
  if (is.null(methods)) methods <- setdiff(names(d)[vapply(d, is.numeric, NA)], x)
  labels <- if (is.null(names(methods))) methods else ifelse(nzchar(names(methods)),
                                                            names(methods), methods)
  methods <- unname(methods)
  miss <- setdiff(methods, names(d))
  if (length(miss)) stop("plot_scan: columns not in data: ", paste(miss, collapse = ", "),
                         call. = FALSE)
  if (!is.null(reference) && !reference %in% methods)
    stop("plot_scan: 'reference' must be one of the methods.", call. = FALSE)
  energy_panel <- ylab
  diff_panel <- if (!is.null(reference))
    sprintf("E - E(%s) (%s)", labels[match(reference, methods)], unit)
  long <- do.call(rbind, lapply(seq_along(methods), function(k) {
    m <- methods[k]
    e <- data.frame(x = d[[x]], method = labels[k], value = d[[m]], panel = energy_panel)
    if (!is.null(range)) e$value[e$value < range[1] | e$value > range[2]] <- NA
    if (is.null(reference)) return(e)
    dd <- data.frame(x = d[[x]], method = labels[k],
                     value = scale * (d[[m]] - d[[reference]]), panel = diff_panel)
    if (!is.null(difference_range))
      dd$value[dd$value < difference_range[1] | dd$value > difference_range[2]] <- NA
    rbind(e, dd)
  }))
  long <- long[is.finite(long$value), , drop = FALSE]
  long$method <- factor(long$method, levels = labels)
  long$panel <- factor(long$panel, levels = c(energy_panel, diff_panel))
  names(long)[1] <- x
  ref <- if (length(limits)) data.frame(value = unname(limits), label = names(limits) %||% "",
                                        panel = energy_panel, linetype = "dotted")
  extra <- if (!is.null(marks)) {
    mk <- as.data.frame(marks)
    data.frame(x = mk$x, y = mk$y, panel = energy_panel, label = mk$label %||% "")
  }
  mins <- NULL
  if (!isFALSE(minima)) {
    use <- if (isTRUE(minima)) methods else intersect(methods, minima)
    mins <- do.call(rbind, lapply(use, function(m) {
      k <- tryCatch(diatomic_constants(d[[x]], d[[m]]), error = function(e) NULL)
      if (is.null(k)) return(NULL)
      data.frame(x = k[["R_e"]], y = k[["E_min"]], panel = energy_panel,
                 label = sprintf("%s minimum", labels[match(m, methods)]))
    }))
  }
  all_marks <- rbind(mins, extra)
  if (!is.null(colors) && !is.null(names(colors)))
    names(colors) <- ifelse(names(colors) %in% methods, labels[match(names(colors), methods)],
                            names(colors))
  if (!is.null(linetypes) && !is.null(names(linetypes)))
    names(linetypes) <- ifelse(names(linetypes) %in% methods,
                               labels[match(names(linetypes), methods)], names(linetypes))
  multi <- !is.null(reference)
  plot_method_comparison(long, x = x, y = "value", colour = "method",
                         panel = if (multi) "panel", reference = ref, colors = colors,
                         linetypes = linetypes, ylab = if (multi) NULL else ylab, xlab = xlab,
                         digits = digits, ncol = 1, scales = "free_y",
                         point_size = point_size, marks = all_marks, interactive = interactive)
}

#' Spectroscopic constants of a diatomic potential energy curve
#'
#' The minimum of a scanned curve E(R): the bond length R_e and energy
#' E_min from a cubic spline through the points (or from a polynomial fit),
#' the dissociation energy D_e = E_inf - E_min when the dissociation limit
#' is given, and the harmonic frequency omega_e from the curvature at the
#' minimum when the masses are given.
#'
#' @param R Bond lengths (Angstrom).
#' @param E Energies (Hartree), one per bond length.
#' @param masses Optional masses of the two atoms (atomic mass units), for
#'   the harmonic frequency.
#' @param E_inf Optional energy of the separated atoms (Hartree), for D_e.
#' @param fit `"spline"` (default): R_e and E_min from a cubic spline
#'   through all points; or `"polynomial"`: from a polynomial of degree
#'   `degree` fitted to the `npoints` points nearest the lowest one (for
#'   points computed close around the minimum).
#' @param npoints,degree Number of points around the lowest one and degree
#'   of the polynomial used for the curvature (and with
#'   `fit = "polynomial"` for the minimum).
#' @return A named numeric vector: `R_e` (Angstrom), `E_min` (Hartree), and
#'   when available `D_e` (Hartree), `k` (force constant, Hartree/Bohr^2)
#'   and `omega_e` (cm^-1).
#' @seealso [plot_scan()].
#' @examples
#' R <- seq(0.9, 1.5, by = 0.05)
#' E <- 0.18 * (1 - exp(-2.2 * (R - 1.128)))^2 - 113.3
#' diatomic_constants(R, E, masses = c(12, 15.995), E_inf = -113.12)
#' @export
diatomic_constants <- function(R, E, masses = NULL, E_inf = NULL,
                               fit = c("spline", "polynomial"), npoints = 7, degree = 4) {
  fit <- match.arg(fit)
  ok <- is.finite(R) & is.finite(E)
  R <- R[ok]; E <- E[ok]
  o <- order(R); R <- R[o]; E <- E[o]
  n <- length(R)
  if (n < 3) stop("diatomic_constants: give at least 3 points.", call. = FALSE)
  i0 <- which.min(E)
  if (i0 == 1 || i0 == n)
    stop("diatomic_constants: the lowest energy is at the end of the scan; ",
         "the minimum is not bracketed.", call. = FALSE)
  # points nearest the lowest one, for the polynomial
  near <- order(abs(seq_len(n) - i0))[seq_len(min(npoints, n))]
  near <- sort(near)
  deg <- min(degree, length(near) - 1)
  t <- (R[near] - R[i0]) / .BOHR                         # Bohr, centred
  cf <- stats::coef(stats::lm(E[near] ~ stats::poly(t, deg, raw = TRUE)))
  poly_d <- function(u, k) {                             # k-th derivative
    p <- 0
    for (j in k:deg) p <- p + cf[j + 1] * prod(seq(j, j - k + 1)) * u^(j - k)
    unname(p)
  }
  if (fit == "spline") {
    f <- stats::splinefun(R, E, method = "fmm")
    opt <- stats::optimize(f, c(R[i0 - 1], R[i0 + 1]), tol = 1e-10)
    R_e <- opt$minimum
    E_min <- opt$objective
  } else {
    t0 <- stats::uniroot(function(u) poly_d(u, 1), range(t))$root
    R_e <- R[i0] + t0 * .BOHR
    E_min <- poly_d(t0, 0)
  }
  out <- c(R_e = R_e, E_min = E_min)
  if (!is.null(E_inf)) out["D_e"] <- E_inf - E_min
  if (!is.null(masses)) {
    stopifnot(length(masses) == 2, all(masses > 0))
    mu <- prod(masses) / sum(masses) * 1822.888486       # electron masses
    k <- poly_d((R_e - R[i0]) / .BOHR, 2)                # Hartree / Bohr^2
    out["k"] <- k
    out["omega_e"] <- sqrt(k / mu) * 219474.6313705      # cm^-1
  }
  out
}

#' Complete-basis-set extrapolation
#'
#' Extrapolates energies computed with a series of correlation-consistent
#' basis sets (cardinal numbers X = 2, 3, 4, ... for DZ, TZ, QZ, ...) to the
#' basis-set limit.
#'
#' * `"correlation"`: the two-point formula for correlation energies,
#'   E(X) = E_CBS + A X^-alpha (Helgaker et al. 1997, alpha = 3), from the
#'   last two values.
#' * `"hf"`: the three-point exponential formula for Hartree-Fock energies,
#'   E(X) = E_CBS + B exp(-c X), from three consecutive cardinal numbers:
#'   E_CBS = (E1 E3 - E2^2) / (E1 + E3 - 2 E2).
#'
#' @param E Energies, one per cardinal number; or a matrix with one row per
#'   quantity (e.g. per method) and one column per cardinal number.
#' @param X Cardinal numbers of the basis sets (e.g. `c(3, 4)`).
#' @param type `"correlation"` or `"hf"`.
#' @param alpha Exponent of the two-point formula.
#' @return The extrapolated value(s).
#' @examples
#' cbs_extrapolate(c(-0.2758, -0.2932), X = c(3, 4))            # correlation
#' cbs_extrapolate(c(-76.0571, -76.0647, -76.0670), X = 3:5, type = "hf")
#' @export
cbs_extrapolate <- function(E, X, type = c("correlation", "hf"), alpha = 3) {
  type <- match.arg(type)
  if (is.matrix(E)) {
    out <- vapply(seq_len(nrow(E)), function(i) cbs_extrapolate(E[i, ], X, type, alpha), 0)
    return(stats::setNames(out, rownames(E)))
  }
  if (length(E) != length(X)) stop("cbs_extrapolate: one energy per cardinal number.",
                                   call. = FALSE)
  if (type == "correlation") {
    if (length(E) < 2) stop("cbs_extrapolate: give two energies.", call. = FALSE)
    k <- utils::tail(seq_along(E), 2)
    x <- X[k]; e <- E[k]
    return(unname((x[2]^alpha * e[2] - x[1]^alpha * e[1]) / (x[2]^alpha - x[1]^alpha)))
  }
  if (length(E) != 3 || any(diff(X) != 1))
    stop("cbs_extrapolate: type = \"hf\" needs three consecutive cardinal numbers.",
         call. = FALSE)
  unname((E[1] * E[3] - E[2]^2) / (E[1] + E[3] - 2 * E[2]))
}
