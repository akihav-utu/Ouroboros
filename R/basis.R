# Basis functions: Slater (STO) and Gaussian (GTO) radial functions, PySCF
# basis sets as tables, least-squares STO-nG fits and radial-function plots.
#
# All radial functions are normalised, int_0^inf R(r)^2 r^2 dr = 1, with r
# in bohr (exponents in bohr^-1 for STO, bohr^-2 for GTO), as in PySCF.

#' Basis set as a table
#'
#' Reads a basis set from PySCF's basis library (or a basis already in
#' PySCF's internal list format) and returns one row per primitive Gaussian
#' of each contracted function.
#'
#' A contracted Gaussian function is a fixed linear combination of
#' primitives, \eqn{\chi(r) = \sum_i c_i N_i r^l e^{-\alpha_i r^2}}, where
#' \eqn{N_i} normalises primitive \eqn{i}. The coefficients \eqn{c_i} are those
#' of the basis file and refer to normalised primitives, as in PySCF.
#' General contractions (several functions sharing one set of exponents, as
#' in the cc-pVXZ sets) give one function per coefficient column.
#'
#' @param basis Basis name known to PySCF (e.g. `"sto-3g"`, `"6-31g*"`,
#'   `"cc-pvdz"`), or a basis in PySCF's format: a list of shells
#'   `list(l, c(exponent, coef1, coef2, ...), ...)`.
#' @param element Element symbol, e.g. `"O"`.
#' @return A data frame with columns `element`, `basis`, `func` (function
#'   label: angular letter and running number within that angular momentum,
#'   e.g. `"s1"`, `"s2"`, `"p1"`), `l`, `shell` (index of the contracted
#'   function), `primitive`, `exponent` (bohr^-2) and `coefficient`.
#'   Primitives with a zero coefficient in a general contraction are left
#'   out.
#' @seealso [gto_function()], [sto_fit()], [plot_radial_functions()].
#' @examples
#' \dontrun{
#' basis_table("sto-3g", "O")
#' }
#' @export
basis_table <- function(basis, element) {
  name <- if (is.character(basis)) basis else "custom"
  raw <- if (is.character(basis)) {
    gb <- reticulate::import("pyscf.gto.basis")
    gb$load(basis, element)
  } else basis
  rows <- list()
  count <- integer(0)
  shell <- 0L
  for (blk in raw) {
    l <- as.integer(blk[[1]])
    prim <- blk[-1]
    # a kappa entry (relativistic bases) may follow l; skip non-vectors
    prim <- prim[vapply(prim, function(p) length(p) >= 2, logical(1))]
    m <- do.call(rbind, lapply(prim, as.numeric))
    for (k in seq_len(ncol(m) - 1)) {
      keep <- m[, k + 1] != 0
      key <- as.character(l)
      count[key] <- if (is.na(count[key])) 1L else count[key] + 1L
      shell <- shell + 1L
      rows[[length(rows) + 1]] <- data.frame(
        element = element, basis = name,
        func = paste0(.l_letter(l), count[key]), l = l, shell = shell,
        primitive = seq_len(sum(keep)), exponent = m[keep, 1],
        coefficient = m[keep, k + 1])
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

.l_letter <- function(l) c("s", "p", "d", "f", "g", "h", "i", "k")[l + 1]

#' Slater and Gaussian radial functions
#'
#' Build normalised radial functions for plots and comparisons.
#' `sto_function()` is a Slater-type function
#' \eqn{R(r) = N r^{n-1} e^{-\zeta r}}; `gto_function()` is a contracted
#' Gaussian \eqn{R(r) = N \sum_i c_i N_i r^l e^{-\alpha_i r^2}}, normalised as
#' a whole (as PySCF does). Evaluate them with [radial_values()].
#'
#' @param zeta Slater exponent (bohr^-1).
#' @param n Principal quantum number of the Slater function (power
#'   \eqn{r^{n-1}}).
#' @param l Angular momentum (for a Slater function it only labels the
#'   function; for a Gaussian it gives the power \eqn{r^l}).
#' @param exponent Gaussian exponents (bohr^-2), or a [basis_table()] data
#'   frame (then `func` picks the function, and `l` comes from the table).
#' @param coefficient Contraction coefficients of normalised primitives.
#' @param func With a [basis_table()] data frame: the function label, e.g.
#'   `"s2"`; may be omitted when the table holds one function.
#' @param name Optional display name.
#' @return An object of class `radial_function`.
#' @examples
#' s <- sto_function(1)
#' g <- gto_function(c(3.42525091, 0.62391373, 0.16885540) / 1.24^2,
#'                   c(0.15432897, 0.53532814, 0.44463454))
#' radial_values(s, 0:3)
#' radial_values(g, 0:3)
#' @export
sto_function <- function(zeta, n = 1, l = n - 1, name = NULL) {
  stopifnot(zeta > 0, n >= 1)
  norm <- (2 * zeta)^(n + 0.5) / sqrt(factorial(2 * n))
  structure(list(type = "STO", zeta = zeta, n = n, l = l, norm = norm,
                 name = if (is.null(name)) sprintf("STO %d%s, zeta = %.4g", n, .l_letter(l), zeta) else name),
            class = "radial_function")
}

#' @rdname sto_function
#' @export
gto_function <- function(exponent, coefficient = 1, l = 0, func = NULL, name = NULL) {
  if (is.data.frame(exponent)) {
    tab <- exponent
    if (!is.null(func)) tab <- tab[tab$func == func, , drop = FALSE]
    if (length(unique(tab$shell)) != 1)
      stop("The table holds several functions; choose one with `func`.", call. = FALSE)
    if (is.null(name)) name <- paste(tab$basis[1], tab$element[1], tab$func[1])
    exponent <- tab$exponent
    coefficient <- tab$coefficient
    l <- tab$l[1]
  }
  coefficient <- rep_len(coefficient, length(exponent))
  stopifnot(all(exponent > 0))
  pn <- .gto_norm(l, exponent)
  s <- .gto_overlap(l, exponent)
  norm <- 1 / sqrt(sum(outer(coefficient * pn, coefficient * pn) * s))
  structure(list(type = "GTO", exponent = exponent, coefficient = coefficient,
                 l = l, prim_norm = pn, norm = norm,
                 name = if (is.null(name)) sprintf("GTO %s, %d primitive%s", .l_letter(l),
                                                   length(exponent), if (length(exponent) > 1) "s" else "") else name),
            class = "radial_function")
}

# normalisation of r^l exp(-a r^2): int r^(2l+2) e^(-2a r^2) dr = Gamma(l+3/2) / (2 (2a)^(l+3/2))
.gto_norm <- function(l, a) sqrt(2 * (2 * a)^(l + 1.5) / gamma(l + 1.5))
# unnormalised radial overlap matrix of r^l exp(-a r^2) primitives
.gto_overlap <- function(l, a) {
  ab <- outer(a, a, `+`)
  gamma(l + 1.5) / (2 * ab^(l + 1.5))
}

#' Values of a radial function
#'
#' @param f A [sto_function()] or [gto_function()] object.
#' @param r Distances from the nucleus (bohr).
#' @param primitives For a Gaussian, return a matrix with one column per
#'   weighted primitive (the columns sum to the function) instead.
#' @return Numeric vector \eqn{R(r)} (or a matrix with `primitives = TRUE`).
#' @export
radial_values <- function(f, r, primitives = FALSE) {
  stopifnot(inherits(f, "radial_function"))
  if (f$type == "STO") return(f$norm * r^(f$n - 1) * exp(-f$zeta * r))
  w <- f$norm * f$coefficient * f$prim_norm
  m <- vapply(seq_along(w), function(i) w[i] * r^f$l * exp(-f$exponent[i] * r^2), numeric(length(r)))
  m <- matrix(m, nrow = length(r))
  if (primitives) m else rowSums(m)
}

#' @export
print.radial_function <- function(x, ...) {
  cat("<radial_function>", x$name, "\n")
  if (x$type == "STO") {
    cat(sprintf("  R(r) = %.6g r^%d exp(-%.6g r)\n", x$norm, x$n - 1, x$zeta))
  } else {
    print(data.frame(exponent = x$exponent, coefficient = x$coefficient), row.names = FALSE)
  }
  invisible(x)
}

#' Least-squares fit of a Slater function by Gaussians (STO-nG)
#'
#' Fits a Slater-type function with `n_gauss` Gaussian primitives by least
#' squares, as Hehre, Stewart and Pople did for the STO-nG basis sets
#' (J. Chem. Phys. 51, 2657 (1969)). The fitted error is
#' \deqn{\varepsilon = \int_0^\infty (R_{STO}(r) - R_{GTO}(r))^2 r^2 dr = 2 - 2 S,}
#' where \eqn{S} is the overlap of the two normalised functions. For fixed
#' exponents the best coefficients follow from linear algebra
#' (\eqn{c \propto A^{-1} b}, with \eqn{A} the primitive overlap matrix and
#' \eqn{b} the primitive-STO overlaps), so only the exponents are optimised.
#'
#' Several angular momenta `l` with one Slater exponent can be fitted with
#' shared Gaussian exponents (the sum of their errors is minimised), which
#' is how the STO-nG "sp shells" are built: `sto_fit(3, n = 2, l = c(0, 1))`.
#'
#' The fit is done for \eqn{\zeta = 1} and then scaled: a Gaussian fit to
#' \eqn{e^{-\zeta r}} has exponents \eqn{\zeta^2 \alpha} and the same
#' coefficients.
#'
#' @param n_gauss Number of Gaussian primitives.
#' @param zeta Slater exponent (bohr^-1).
#' @param n Principal quantum number of the Slater function.
#' @param l Angular momentum (or several, fitted with shared exponents);
#'   default `n - 1` for `n` = 1 and 2 means 1s and 2p; use `l = 0` with
#'   `n = 2` for 2s.
#' @param start Optional starting exponents (for `zeta = 1`).
#' @return An object of class `sto_fit`: a list with `exponents`,
#'   `coefficients` (matrix, one column per `l`), `error` and `overlap` (per
#'   `l`), `zeta`, `n`, `l`, the radial functions `sto` and `gto` (lists per
#'   `l`), and `basis`, the fitted shells in PySCF's format (for
#'   `gto_M(basis = list(H = fit$basis))`).
#' @examples
#' fit <- sto_fit(3)          # STO-3G 1s for zeta = 1
#' fit$exponents              # 2.2277 0.4058 0.1098 (Hehre et al. 1969)
#' sto_fit(3, zeta = 1.24)$exponents
#' @export
sto_fit <- function(n_gauss, zeta = 1, n = 1, l = n - 1, start = NULL) {
  stopifnot(n_gauss >= 1, zeta > 0, all(l <= n - 1))
  stos <- lapply(l, function(li) sto_function(1, n, li))
  # overlap of an STO (zeta = 1) and a normalised Gaussian primitive r^l e^(-a r^2)
  # quadrature on a logarithmic grid, r = e^u, dr = r du (trapezoid in u is
  # very accurate for these smooth, decaying integrands)
  u <- seq(log(1e-7), log(120), length.out = 3000)
  rq <- exp(u)
  wq <- rq * (u[2] - u[1])
  sto_q <- lapply(stos, function(s) radial_values(s, rq))
  b_vec <- function(a, li, k)
    drop(crossprod(wq * sto_q[[k]] * rq^(li + 2), exp(-outer(rq^2, a)))) * .gto_norm(li, a)
  best_c <- function(a) {
    lapply(seq_along(l), function(k) {
      A <- .gto_overlap(l[k], a) * outer(.gto_norm(l[k], a), .gto_norm(l[k], a))
      b <- b_vec(a, l[k], k)
      c <- solve(A, b)
      S <- sum(b * c) / sqrt(sum(c * (A %*% c)))
      list(c = c / sqrt(sum(c * (A %*% c))), S = S)
    })
  }
  obj <- function(la) {
    a <- exp(la)
    if (any(!is.finite(a)) || any(diff(sort(a)) / max(a) < 1e-6)) return(1e3)
    sol <- tryCatch(best_c(a), error = function(e) NULL)
    if (is.null(sol)) return(1e3)
    sum(vapply(sol, function(s) 2 - 2 * s$S, numeric(1)))
  }
  starts <- if (!is.null(start)) list(log(start)) else {
    centre <- if (n == 1) 0.27 else 0.12 / n
    lapply(c(2.5, 4, 6), function(ratio)
      log(centre) + log(ratio) * (rev(seq_len(n_gauss)) - (n_gauss + 1) / 2))
  }
  fits <- lapply(starts, function(s0) {
    if (n_gauss == 1) {
      o <- stats::optimize(function(x) obj(x), c(-8, 6), tol = 1e-12)
      list(par = o$minimum, value = o$objective)
    } else stats::optim(s0, obj, method = "BFGS", control = list(reltol = 1e-14, maxit = 1000))
  })
  fit <- fits[[which.min(vapply(fits, `[[`, numeric(1), "value"))]]
  # the error surface is flat near the minimum: restart BFGS (fresh Hessian)
  # until the error no longer drops
  if (n_gauss > 1) for (it in 1:20) {
    f2 <- stats::optim(fit$par, obj, method = "BFGS", control = list(reltol = 1e-16, maxit = 1000))
    done <- fit$value - f2$value < 1e-14 * max(fit$value, 1e-300)
    if (f2$value < fit$value) fit <- f2
    if (done) break
  }
  a <- exp(fit$par)
  ord <- order(a, decreasing = TRUE)
  a <- a[ord]
  sol <- best_c(a)
  coef <- vapply(sol, function(s) s$c, numeric(n_gauss))
  coef <- matrix(coef, nrow = n_gauss, dimnames = list(NULL, paste0(n, .l_letter(l))))
  # sign convention: positive largest coefficient
  for (k in seq_along(l)) if (coef[which.max(abs(coef[, k])), k] < 0) coef[, k] <- -coef[, k]
  S <- vapply(sol, `[[`, numeric(1), "S")
  a_z <- a * zeta^2
  label <- function(k) sprintf("STO-%dG %d%s", n_gauss, n, .l_letter(l[k]))
  out <- list(
    exponents = a_z, coefficients = coef, zeta = zeta, n = n, l = l, n_gauss = n_gauss,
    overlap = stats::setNames(S, colnames(coef)),
    error = stats::setNames(2 - 2 * S, colnames(coef)),
    sto = stats::setNames(lapply(l, function(li) sto_function(zeta, n, li)), colnames(coef)),
    gto = stats::setNames(lapply(seq_along(l), function(k)
      gto_function(a_z, coef[, k], l[k], name = label(k))), colnames(coef)),
    basis = lapply(seq_along(l), function(k)
      c(list(as.integer(l[k])), lapply(seq_len(n_gauss), function(i) unname(c(a_z[i], coef[i, k]))))))
  structure(out, class = "sto_fit")
}

#' @export
print.sto_fit <- function(x, ...) {
  cat(sprintf("<sto_fit> STO-%dG fit of the %s Slater function(s), zeta = %.4g\n",
              x$n_gauss, paste(colnames(x$coefficients), collapse = "/"), x$zeta))
  print(data.frame(exponent = x$exponents, x$coefficients, check.names = FALSE), row.names = FALSE)
  cat("least-squares error:", paste(sprintf("%s %.3e", names(x$error), x$error), collapse = ", "), "\n")
  invisible(x)
}

#' Plot radial functions
#'
#' Draws Slater and Gaussian radial functions with 'ggplot2', for example a
#' Slater function and its STO-nG fits. Three quantities can be shown: the
#' radial function \eqn{R(r)}, the radial probability density
#' \eqn{r^2 R(r)^2}, or the difference from a reference function.
#'
#' @param functions A named list of [sto_function()] / [gto_function()]
#'   objects (names are used in the legend), a single one, or an
#'   [sto_fit()] result (the Slater function and its fit), or a list of
#'   [sto_fit()] results (one Slater function, several fits).
#' @param quantity `"radial"` (\eqn{R}), `"density"` (\eqn{r^2R^2}) or
#'   `"difference"` (\eqn{R - R_{ref}}).
#' @param reference Name (or index) of the reference for `"difference"`;
#'   default the first function.
#' @param range Range of r (in `unit`); default from 0 to where all
#'   densities have died off.
#' @param log Logarithmic y axis (positive values only), e.g. to see the
#'   tails.
#' @param primitives Also draw the weighted primitives of the Gaussian
#'   functions (thin dashed lines), which sum to the function.
#' @param unit `"bohr"` or `"angstrom"` for the r axis. Function values are
#'   always in atomic units (bohr^-3/2).
#' @param n Number of points.
#' @param colors Optional colours, one per function.
#' @param interactive Return an interactive 'plotly' version with hover
#'   texts; default `getOption("Ouroboros.interactive", FALSE)`.
#' @return A ggplot object (or a plotly object with `interactive = TRUE`).
#' @examples
#' fits <- list(sto_fit(1), sto_fit(3))
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot_radial_functions(fits)
#'   plot_radial_functions(fits, quantity = "difference")
#' }
#' @export
plot_radial_functions <- function(functions, quantity = c("radial", "density", "difference"),
                                  reference = 1, range = NULL, log = FALSE,
                                  primitives = FALSE, unit = c("bohr", "angstrom"),
                                  n = 500, colors = NULL,
                                  interactive = getOption("Ouroboros.interactive", FALSE)) {
  .need_ggplot2()
  quantity <- match.arg(quantity)
  unit <- match.arg(unit)
  fl <- .as_function_list(functions)
  to_r <- if (unit == "bohr") 1 else 1 / .BOHR
  if (is.null(range)) {
    probe <- seq(0, 60, length.out = 6000)
    rmax <- max(vapply(fl, function(f) {
      d <- probe^2 * radial_values(f, probe)^2
      max(probe[d > 1e-3 * max(d)])
    }, numeric(1)))
    range <- c(0, rmax * 1.15 / to_r)
  }
  r_unit <- seq(range[1], range[2], length.out = n)
  r <- r_unit * to_r
  val <- function(f) switch(quantity, radial = radial_values(f, r),
                            density = r^2 * radial_values(f, r)^2,
                            difference = radial_values(f, r))
  ref <- if (quantity == "difference") val(fl[[reference]]) else 0
  nm <- names(fl)
  d <- do.call(rbind, lapply(nm, function(k)
    data.frame(func = k, r = r_unit, y = val(fl[[k]]) - ref)))
  if (quantity == "difference") d <- d[d$func != nm[if (is.numeric(reference)) reference else match(reference, nm)], ]
  d$func <- factor(d$func, levels = nm)
  ylab <- switch(quantity, radial = "R(r) (a.u.)",
                 density = "r\u00b2R(r)\u00b2 (bohr\u207b\u00b9)",
                 difference = sprintf("R(r) \u2212 R_ref(r), ref = %s", nm[if (is.numeric(reference)) reference else match(reference, nm)]))
  d$text <- sprintf("%s<br>r = %.4g %s<br>%s = %.5g", d$func, d$r, unit,
                    switch(quantity, radial = "R", density = "r\u00b2R\u00b2", difference = "\u0394R"), d$y)
  if (log) d <- d[d$y > 0, ]
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$r, y = .data$y, colour = .data$func, group = .data$func))
  if (primitives && quantity != "difference") {
    pr <- do.call(rbind, lapply(nm, function(k) {
      f <- fl[[k]]
      if (f$type != "GTO" || length(f$exponent) < 2) return(NULL)
      m <- radial_values(f, r, primitives = TRUE)
      if (quantity == "density") return(NULL)
      do.call(rbind, lapply(seq_len(ncol(m)), function(i)
        data.frame(func = k, prim = paste(k, i), r = r_unit, y = m[, i],
                   text = sprintf("%s, primitive %d<br>alpha = %.5g, c = %.5g", k, i,
                                  f$exponent[i], f$coefficient[i]))))
    }))
    if (!is.null(pr) && nrow(pr)) {
      if (log) pr <- pr[pr$y > 0, ]
      pr$func <- factor(pr$func, levels = nm)
      p <- p + suppressWarnings(ggplot2::geom_line(
        data = pr, ggplot2::aes(group = .data$prim, text = .data$text),
        linetype = "dashed", linewidth = 0.35, alpha = 0.8))
    }
  }
  if (quantity == "difference") p <- p + ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3)
  p <- p + suppressWarnings(ggplot2::geom_line(ggplot2::aes(text = .data$text), linewidth = 0.8)) +
    ggplot2::labs(x = sprintf("r (%s)", if (unit == "bohr") "bohr" else "\u00c5"), y = ylab, colour = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "right")
  cols <- if (is.null(colors)) .radial_colours(nm, fl) else colors
  p <- p + ggplot2::scale_colour_manual(values = cols, breaks = nm)
  if (log) p <- p + ggplot2::scale_y_log10()
  .interactive_plot(p, interactive)
}

# named list of radial functions from the accepted inputs
.as_function_list <- function(x) {
  if (inherits(x, "radial_function")) return(stats::setNames(list(x), x$name))
  if (inherits(x, "sto_fit")) x <- list(x)
  out <- list()
  for (i in seq_along(x)) {
    e <- x[[i]]
    if (inherits(e, "sto_fit")) {
      # one Slater curve: R = N r^(n-1) e^(-zeta r) is the same for every l
      for (k in seq_along(e$l)) {
        sname <- sprintf("STO %s", paste(colnames(e$coefficients), collapse = "/"))
        if (is.null(out[[sname]])) out[[sname]] <- e$sto[[k]]
        gname <- if (length(e$l) == 1) sprintf("STO-%dG", e$n_gauss) else e$gto[[k]]$name
        out[[gname]] <- e$gto[[k]]
      }
    } else if (inherits(e, "radial_function")) {
      nm <- names(x)[i]
      out[[if (is.null(nm) || nm == "") e$name else nm]] <- e
    } else stop("Expected radial functions or sto_fit results.", call. = FALSE)
  }
  out
}

# Slater functions black/grey, Gaussians from a colour-blind-safe palette
.radial_colours <- function(nm, fl) {
  pal <- c("#d95f02", "#1b9e77", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#2166ac")
  is_sto <- vapply(fl, function(f) f$type == "STO", logical(1))
  cols <- character(length(nm))
  cols[is_sto] <- c("black", "grey45", "grey70")[seq_len(sum(is_sto))]
  cols[!is_sto] <- rep_len(pal, sum(!is_sto))
  stats::setNames(cols, nm)
}

#' Composition of a basis set
#'
#' Summarises a basis set per element in the usual notation: the
#' primitives in parentheses and the contracted functions in brackets,
#' e.g. `(10s4p1d)/[3s2p1d]` for oxygen in cc-pVDZ, together with the
#' number of basis functions (spherical, 2l + 1 per shell).
#'
#' @param basis One or more basis names known to PySCF.
#' @param elements Element symbols.
#' @return A data frame with columns `basis`, `element`, `primitives`,
#'   `contracted`, `n_primitives` (distinct exponents per angular momentum,
#'   counted with 2l + 1) and `n_functions`.
#' @seealso [basis_table()], [plot_basis_exponents()].
#' @examples
#' \dontrun{
#' basis_summary(c("sto-3g", "6-31g*", "cc-pvdz"), c("O", "H"))
#' }
#' @export
basis_summary <- function(basis, elements) {
  rows <- list()
  for (b in basis) for (el in elements) {
    tb <- basis_table(b, el)
    ls <- sort(unique(tb$l))
    # distinct primitives per l (general contractions share exponents)
    n_prim <- vapply(ls, function(l) length(unique(signif(tb$exponent[tb$l == l], 10))), numeric(1))
    n_con <- vapply(ls, function(l) length(unique(tb$shell[tb$l == l])), numeric(1))
    rows[[length(rows) + 1]] <- data.frame(
      basis = b, element = el,
      primitives = paste0("(", paste0(n_prim, .l_letter(ls), collapse = ""), ")"),
      contracted = paste0("[", paste0(n_con, .l_letter(ls), collapse = ""), "]"),
      n_primitives = sum(n_prim * (2 * ls + 1)),
      n_functions = sum(n_con * (2 * ls + 1)))
  }
  do.call(rbind, rows)
}

#' Plot the exponents of a basis set
#'
#' Draws each contracted function of a basis set as a row of dots, one dot
#' per primitive at its exponent (log scale), with the dot size giving the
#' weight |c| of the primitive and a line spanning the primitives of the
#' function. Tight functions (large exponents, near the nucleus) are on the
#' right, diffuse ones on the left. With several basis sets, each gets a
#' panel, so how the families are built can be compared at a glance.
#'
#' @param basis One or more basis names known to PySCF, or a
#'   [basis_table()] data frame (which may hold several basis sets).
#' @param element Element symbol.
#' @param ncol Number of panel columns.
#' @param interactive Return an interactive 'plotly' version with hover
#'   texts; default `getOption("Ouroboros.interactive", FALSE)`.
#' @return A ggplot object (or a plotly object with `interactive = TRUE`).
#' @seealso [basis_table()], [basis_summary()].
#' @examples
#' \dontrun{
#' plot_basis_exponents(c("sto-3g", "6-31g*", "cc-pvdz", "aug-cc-pvdz"), "O")
#' }
#' @export
plot_basis_exponents <- function(basis, element = NULL, ncol = 1,
                                 interactive = getOption("Ouroboros.interactive", FALSE)) {
  .need_ggplot2()
  tb <- if (is.data.frame(basis)) basis else
    do.call(rbind, lapply(basis, function(b) basis_table(b, element)))
  tb$basis <- factor(tb$basis, levels = unique(tb$basis))
  # rows: functions in the order s1, s2, ..., p1, ... from the top
  key <- unique(tb[order(tb$l, as.integer(sub("^[a-z]", "", tb$func))), c("l", "func")])
  tb$row <- factor(tb$func, levels = rev(unique(key$func)))
  tb$weight <- abs(tb$coefficient)
  tb$shell_type <- factor(.l_letter(tb$l), levels = .l_letter(0:7))
  tb$text <- sprintf("%s %s %s<br>primitive %d: alpha = %.5g bohr^-2<br>c = %.5g",
                     tb$basis, tb$element, tb$func, tb$primitive, tb$exponent, tb$coefficient)
  span <- do.call(rbind, lapply(split(tb, list(tb$basis, tb$func), drop = TRUE), function(d)
    data.frame(basis = d$basis[1], row = d$row[1], shell_type = d$shell_type[1],
               lo = min(d$exponent), hi = max(d$exponent))))
  cols <- c(s = "#2166ac", p = "#d95f02", d = "#1b9e77", f = "#7570b3", g = "#e7298a",
            h = "#66a61e", i = "#a6761d", k = "#666666")
  p <- ggplot2::ggplot(tb, ggplot2::aes(y = .data$row, colour = .data$shell_type)) +
    ggplot2::geom_segment(data = span, ggplot2::aes(x = .data$lo, xend = .data$hi,
                                                    yend = .data$row), linewidth = 0.4) +
    suppressWarnings(ggplot2::geom_point(ggplot2::aes(x = .data$exponent, size = .data$weight,
                                                      text = .data$text), alpha = 0.85)) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_size_area(max_size = 3.5, limits = c(0, max(tb$weight)), guide = "none") +
    ggplot2::scale_colour_manual(values = cols, drop = TRUE) +
    ggplot2::facet_wrap(~basis, ncol = ncol, scales = "free_y") +
    ggplot2::labs(x = "exponent alpha (bohr^-2), log scale; diffuse <-  -> tight",
                  y = NULL, colour = "l") +
    ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major.y = ggplot2::element_blank())
  .interactive_plot(p, interactive)
}

#' A single basis function on a grid
#'
#' `basis_function_cube()` evaluates one atomic basis function of a PySCF
#' molecule on a grid (via [orbital_cube()] with a unit coefficient
#' vector); `addBasisFunction()` adds it to a viewer as positive and
#' negative isosurfaces, like [addOrbital()]. This shows what the basis set
#' offers: a tight core s function, the inner and outer parts of a split
#' valence shell, a d polarisation function on oxygen, or a diffuse s
#' function.
#'
#' @param mol A PySCF `Mole` (or a mean-field object, whose `mol` is used).
#' @param ao The basis function: an R index (1-based) or a label as in
#'   `mol$ao_labels()`, e.g. `"0 O 3dz^2"` (atoms counted from 0 as in
#'   PySCF; spaces at the ends are ignored).
#' @param nx,ny,nz,resolution,margin Grid, see [cubegen_orbital()].
#' @inheritParams addOrbital
#' @return An `ouroboros_cube`, or the widget.
#' @examples
#' \dontrun{
#' library(RPySCF)
#' mol <- gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
#'              basis = "6-31g*", verbose = 0)
#' NGLVieweR_mole(mol) |> addBasisFunction(mol, "0 O 3dz^2", isolevel = 0.1)
#' }
#' @export
basis_function_cube <- function(mol, ao, nx = 60, ny = 60, nz = 60,
                                resolution = NULL, margin = 5) {
  mol <- .as_mole(mol)
  j <- .ao_index(mol, ao)
  e <- numeric(mol$nao_nr())
  e[j] <- 1
  orbital_cube(mol, orbital = 1L, mo_coeff = matrix(e, ncol = 1), nx = nx, ny = ny, nz = nz,
               resolution = resolution, margin = margin)
}

#' @rdname basis_function_cube
#' @export
addBasisFunction <- function(NGLVieweR, mol, ao, isolevel = 0.05, color = c("blue", "red"),
                             opacity = 0.6, name = NULL, nx = 60, ny = 60, nz = 60,
                             resolution = NULL, margin = 5, digits = 4,
                             param = list(), material = NULL, theme = NULL) {
  if (missing(color)) color <- NULL
  if (missing(opacity)) opacity <- NULL
  mol <- .as_mole(mol)
  if (is.null(name)) name <- trimws(as.character(unlist(mol$ao_labels()))[.ao_index(mol, ao)])
  cube <- basis_function_cube(mol, ao, nx, ny, nz, resolution, margin)
  addCube(NGLVieweR, cube, isolevel = isolevel, sign = "both", color = color,
          opacity = opacity, name = name, digits = digits, param = param,
          material = material, theme = theme)
}

.ao_index <- function(mol, ao) {
  labels <- trimws(as.character(unlist(mol$ao_labels())))
  if (is.numeric(ao)) {
    if (length(ao) != 1 || ao < 1 || ao > length(labels)) stop("'ao' is out of range.", call. = FALSE)
    return(as.integer(ao))
  }
  j <- which(labels == trimws(ao))
  if (length(j) != 1) {
    stop(sprintf("'ao' must be one of mol$ao_labels(), e.g. '%s'.", labels[1]), call. = FALSE)
  }
  j
}
