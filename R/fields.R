#' Density and potential cubes
#'
#' `density_cube()` and `mep_cube()` compute the electron density and the
#' molecular electrostatic potential on a grid with
#' `pyscf.tools.cubegen.density` and `.mep` and return them as
#' `ouroboros_cube`s (Bohr, atomic units), e.g. for [addCube()],
#' [electric_field()] or cube arithmetic. The grid depends only on the atoms
#' of the `Mole` (ghost atoms included), `nx`, `ny`, `nz`, `resolution` and
#' `margin`, so molecules with the same atom positions give cubes on the same
#' grid. Needs 'RPySCF'.
#'
#' @inheritParams addDensity
#' @return An `ouroboros_cube`.
#' @export
density_cube <- function(mf, dm = NULL, nx = 60, ny = 60, nz = 60,
                         resolution = NULL, margin = 5) {
  .cube_tempfile(cubegen_density, .as_mole(mf), .density_matrix(mf, dm, "total"),
                 nx, ny, nz, resolution, margin)
}

#' @rdname density_cube
#' @export
mep_cube <- function(mf, dm = NULL, nx = 60, ny = 60, nz = 60,
                     resolution = NULL, margin = 5) {
  .cube_tempfile(cubegen_mep, .as_mole(mf), .density_matrix(mf, dm, "total"),
                 nx, ny, nz, resolution, margin)
}

#' Density difference of a complex and its parts
#'
#' `density_difference()` computes
#' \eqn{\Delta\rho = \rho_{AB} - \rho_A - \rho_B}{d_rho = rho_AB - rho_A - rho_B}:
#' how the electron density changes when the parts form the complex, e.g.
#' the hydrogen-bond density shift of a base pair. `addDensityDifference()`
#' draws it as two isosurfaces; by default red where the complex has more
#' electrons and blue where it has fewer.
#'
#' The parts must have their atoms at the same positions as in the complex
#' and the same basis set on each atom. Each part's density matrix is placed
#' into the complex's basis (the part's basis functions are a subset of the
#' complex's), so \eqn{\Delta\rho} is evaluated exactly, from one density
#' matrix, on the complex's grid. Parts computed in the full basis of the
#' complex (ghost atoms for the partner, counterpoise style) give the
#' counterpoise-corrected density difference. Needs 'RPySCF'.
#'
#' @param mf Converged mean-field object of the complex.
#' @param parts List of converged mean-field objects of the parts.
#' @param dm Density matrix of the complex instead of `mf`'s.
#' @param nx,ny,nz,resolution,margin Grid, see [cubegen_orbital()].
#' @return `density_difference()`: an `ouroboros_cube` (e/Bohr^3).
#' @export
density_difference <- function(mf, parts, dm = NULL, nx = 60, ny = 60, nz = 60,
                               resolution = NULL, margin = 4) {
  mol <- .as_mole(mf)
  D <- .density_matrix(mf, dm, "total")
  if (!is.list(parts) || inherits(parts, "python.builtin.object")) parts <- list(parts)
  for (p in parts) {
    D <- D - .embed_dm(mol, .as_mole(p), .density_matrix(p, NULL, "total"))
  }
  cube <- .cube_tempfile(cubegen_density, mol, D, nx, ny, nz, resolution, margin)
  cube$comment[1] <- "Ouroboros: density difference (complex - parts)"
  cube
}

#' @rdname density_difference
#' @param NGLVieweR An NGLVieweR widget.
#' @param isolevel Value of the isosurfaces (+ and -), e/Bohr^3.
#' @param color Colours of the positive (density gained) and negative
#'   (density lost) surfaces.
#' @param opacity,name,digits,param,material,theme As in [addCube()].
#' @return `addDensityDifference()`: the widget; the cube is in
#'   `attr(widget, "density_difference")`.
#' @export
addDensityDifference <- function(NGLVieweR, mf, parts, isolevel = 0.002,
                                 color = c("red", "blue"), opacity = 0.6,
                                 name = "density difference", nx = 60, ny = 60, nz = 60,
                                 resolution = NULL, margin = 4, digits = 5,
                                 param = list(), material = NULL, theme = NULL) {
  if (missing(color)) color <- if (is.null(theme)) c("red", "blue") else NULL
  if (missing(opacity)) opacity <- NULL
  cube <- density_difference(mf, parts, nx = nx, ny = ny, nz = nz,
                             resolution = resolution, margin = margin)
  w <- addCube(NGLVieweR, cube, isolevel = isolevel, sign = "both", color = color,
               opacity = opacity, name = name, digits = digits, param = param,
               material = material, theme = theme)
  attr(w, "density_difference") <- cube
  w
}

#' Electrostatic potential at points
#'
#' The molecular electrostatic potential (nuclei and electrons, atomic
#' units) at arbitrary points, computed as `pyscf.tools.cubegen.mep` does
#' (3-centre integrals with point charges), in blocks of points. Ghost
#' atoms have no nuclear charge, so a part computed in a complex's basis
#' gives the potential of that part alone. Needs 'RPySCF'.
#'
#' @param mf A converged mean-field object (or a `Mole` with `dm`).
#' @param points Data frame with `x`, `y`, `z` (Angstrom), or a 3-column
#'   matrix.
#' @param dm Density matrix instead of `mf`'s.
#' @return The potential at the points (Hartree per unit charge).
#' @export
mep_points <- function(mf, points, dm = NULL) {
  mol <- .as_mole(mf)
  D <- .density_matrix(mf, dm, "total")
  P <- if (is.data.frame(points)) as.matrix(points[c("x", "y", "z")]) else as.matrix(points)
  py <- reticulate::py_run_string(paste(
    "def _ouroboros_mep_points(mol, dm, coords, blksize=400):",
    "    import numpy as np",
    "    from pyscf import gto, df",
    "    coords = np.asarray(coords, dtype=float).reshape(-1, 3)",
    "    dm = np.asarray(dm, dtype=float)",
    "    z, r = mol.atom_charges(), mol.atom_coords()",
    "    d = np.linalg.norm(coords[:, None, :] - r[None, :, :], axis=2)",
    "    v = (z[None, :] / d).sum(axis=1)",
    "    for p0 in range(0, len(coords), blksize):",
    "        fake = gto.fakemol_for_charges(coords[p0:p0 + blksize])",
    "        if mol.cart:",
    "            fake.cart = True",
    "        ints = df.incore.aux_e2(mol, fake)",
    "        v[p0:p0 + blksize] -= np.einsum('ijp,ij->p', ints, dm)",
    "    return v",
    sep = "\n"), local = TRUE, convert = FALSE)
  v <- py[["_ouroboros_mep_points"]](mol, D, reticulate::np_array(P / .BOHR))
  as.numeric(reticulate::py_to_r(v))
}

#' Electric field at points
#'
#' The electric field \eqn{E = -\nabla V}{E = -grad V} at given points,
#' either from a mean-field object (central differences of [mep_points()]
#' with step `h`), or from a potential on a grid (e.g. [mep_cube()]):
#' central differences on the grid, then trilinear interpolation; the grid
#' must have orthogonal axes (as `cubegen` grids have). Close to nuclei the
#' potential has cusps; use points at least about 0.5 Angstrom away from the
#' atoms whose field is computed.
#'
#' @param potential A converged mean-field object, or an `ouroboros_cube`
#'   of the potential (Hartree per unit charge, Bohr grid).
#' @param points Data frame with `x`, `y`, `z` in Angstrom, e.g. from
#'   [plane_points()].
#' @param h Finite-difference step (Angstrom) with a mean-field object.
#' @return `points` with the columns `Ex`, `Ey`, `Ez` and `E` (magnitude) in
#'   atomic units (1 a.u. = 51.42 V/Angstrom); `NA` outside a grid.
#' @export
electric_field <- function(potential, points, h = 0.005) {
  if (!inherits(potential, "ouroboros_cube")) {
    P <- as.matrix(points[c("x", "y", "z")])
    shifted <- do.call(rbind, lapply(1:3, function(k) {
      d <- matrix(0, nrow(P), 3); d[, k] <- h
      rbind(P + d, P - d)
    }))
    v <- matrix(mep_points(potential, shifted), nrow(P))
    E <- -(v[, c(1, 3, 5), drop = FALSE] - v[, c(2, 4, 6), drop = FALSE]) / (2 * h / .BOHR)
    out <- as.data.frame(points)
    out$Ex <- E[, 1]; out$Ey <- E[, 2]; out$Ez <- E[, 3]
    out$E <- sqrt(rowSums(E^2))
    return(out)
  }
  ax <- potential$axes
  if (max(abs(ax[row(ax) != col(ax)])) > 1e-8) {
    stop("electric_field: the cube axes must be along x, y and z.", call. = FALSE)
  }
  h <- diag(ax)
  V <- potential$data
  n <- dim(V)
  grad <- function(k) {
    d <- function(a, b) {
      idx <- function(s) {
        l <- list(seq_len(n[1]), seq_len(n[2]), seq_len(n[3]))
        l[[k]] <- s
        do.call(`[`, c(list(V), l, list(drop = FALSE)))
      }
      idx(a) - idx(b)
    }
    g <- array(0, n)
    i <- seq_len(n[k])
    inner <- i[-c(1, n[k])]
    put <- function(s, v) {
      l <- list(seq_len(n[1]), seq_len(n[2]), seq_len(n[3]))
      l[[k]] <- s
      g <<- do.call(`[<-`, c(list(g), l, list(value = v)))
    }
    put(inner, d(inner + 1, inner - 1) / (2 * h[k]))
    put(1, d(2, 1) / h[k])
    put(n[k], d(n[k], n[k] - 1) / h[k])
    g
  }
  G <- lapply(1:3, grad)
  P <- sweep(as.matrix(points[c("x", "y", "z")]) / .BOHR, 2, potential$origin)
  u <- sweep(P, 2, h, "/")
  i0 <- floor(u)
  inside <- rowSums(i0 >= 0 & sweep(i0, 2, n - 1, "<")) == 3
  f <- u - i0
  E <- matrix(NA_real_, nrow(P), 3)
  if (any(inside)) {
    ii <- i0[inside, , drop = FALSE] + 1
    ff <- f[inside, , drop = FALSE]
    for (k in 1:3) {
      acc <- 0
      for (a in 0:1) for (b in 0:1) for (cc in 0:1) {
        w <- (if (a) ff[, 1] else 1 - ff[, 1]) * (if (b) ff[, 2] else 1 - ff[, 2]) *
          (if (cc) ff[, 3] else 1 - ff[, 3])
        acc <- acc + w * G[[k]][cbind(ii[, 1] + a, ii[, 2] + b, ii[, 3] + cc)]
      }
      E[inside, k] <- -acc
    }
  }
  out <- as.data.frame(points)
  out$Ex <- E[, 1]; out$Ey <- E[, 2]; out$Ez <- E[, 3]
  out$E <- sqrt(rowSums(E^2))
  out
}

#' Points on the plane of a molecule
#'
#' A regular grid of points on the best plane (least squares) through the
#' atoms of a planar molecule such as a base pair, e.g. for
#' [electric_field()].
#'
#' @param x A molecule.
#' @param spacing Grid spacing (Angstrom).
#' @param margin Extent beyond the atoms (Angstrom).
#' @param atoms Atom numbers that define the plane (default all).
#' @param offset Shift of the plane along its normal (Angstrom).
#' @param extent Instead of `margin`: half-widths of a box centred on the
#'   atoms, `c(along e1, along e2)` or one number for both (Angstrom).
#' @return A data frame with `x`, `y`, `z` (Angstrom), the in-plane
#'   coordinates `u`, `v`, and the distance `d_atom` to the nearest atom.
#'   The plane's centre, axes and normal are in `attr(, "plane")`.
#' @export
plane_points <- function(x, spacing = 0.5, margin = 2, atoms = NULL, offset = 0,
                         extent = NULL) {
  m <- as_molecule(x)
  xyz <- as.matrix(m[c("x", "y", "z")])
  sel <- if (is.null(atoms)) seq_len(nrow(m)) else atoms
  c0 <- colMeans(xyz[sel, , drop = FALSE])
  v <- svd(sweep(xyz[sel, , drop = FALSE], 2, c0))$v
  e1 <- v[, 1]; e2 <- v[, 2]; nrm <- v[, 3]
  pu <- sweep(xyz, 2, c0) %*% e1
  pv <- sweep(xyz, 2, c0) %*% e2
  if (is.null(extent)) {
    lim <- cbind(c(min(pu) - margin, max(pu) + margin), c(min(pv) - margin, max(pv) + margin))
  } else {
    h <- rep_len(as.numeric(extent), 2)
    lim <- cbind(c(-h[1], h[1]), c(-h[2], h[2]))
  }
  u <- seq(lim[1, 1], lim[2, 1], by = spacing)
  w <- seq(lim[1, 2], lim[2, 2], by = spacing)
  g <- expand.grid(u = u, v = w)
  P <- matrix(c0, nrow(g), 3, byrow = TRUE) + outer(g$u, e1) + outer(g$v, e2) +
    offset * matrix(nrm, nrow(g), 3, byrow = TRUE)
  d <- sqrt(apply(P, 1, function(p) min(colSums((t(xyz) - p)^2))))
  out <- data.frame(x = P[, 1], y = P[, 2], z = P[, 3], u = g$u, v = g$v, d_atom = d)
  attr(out, "plane") <- list(centre = c0, e1 = e1, e2 = e2, normal = nrm)
  out
}

#' Add electric-field arrows
#'
#' Draws the electric field at points (from [electric_field()]) as arrows
#' centred on the points, pointing along the field (the direction of the
#' force on a positive charge). The field strength varies by orders of
#' magnitude, so the arrow length grows with its square root, up to
#' `max_length` at `E_max`; the colour gives the strength on `colorScale`.
#' Each arrow is a cylinder and a cone, so the head size is set separately.
#' For a less busy picture see [field_lines()] and [addContours()].
#'
#' @param NGLVieweR An NGLVieweR widget.
#' @param field Data frame from [electric_field()].
#' @param max_length Arrow length (Angstrom) at `E_max` and above.
#' @param E_max Field strength (a.u.) of the longest arrows and the top of
#'   the colour scale; default the 95th percentile of `field$E`.
#' @param colorScale Colours from weak to strong fields.
#' @param radius Shaft radius (Angstrom).
#' @param head_radius,head_length Size of the arrow heads (Angstrom); the
#'   head is at most 60 % of a short arrow.
#' @param name Name of the component.
#' @return The widget; `attr(widget, "E_max")` is the field strength of the
#'   longest arrows.
#' @export
addFieldArrows <- function(NGLVieweR, field, max_length = 0.9, E_max = NULL,
                           colorScale = c("#FDE725", "#35B779", "#31688E", "#440154"),
                           radius = 0.03, head_radius = 0.09, head_length = 0.25,
                           name = "electric field") {
  f <- field[is.finite(field$E) & field$E > 0, ]
  if (is.null(E_max)) E_max <- as.numeric(stats::quantile(f$E, 0.95))
  s <- pmin(f$E / E_max, 1)
  len <- max_length * sqrt(s)
  dir <- as.matrix(f[c("Ex", "Ey", "Ez")]) / f$E
  ramp <- grDevices::colorRamp(colorScale)(s)
  col <- grDevices::rgb(ramp[, 1], ramp[, 2], ramp[, 3], maxColorValue = 255)
  P <- as.matrix(f[c("x", "y", "z")])
  w <- .add_action(NGLVieweR, c(list(type = "shape"), .arrow_shape(
    P - dir * len / 2, P + dir * len / 2, col, radius, head_radius, head_length, name)))
  attr(w, "E_max") <- E_max
  w
}

#' Potential on the plane of a molecule
#'
#' The molecular electrostatic potential on a grid of points in a plane (by
#' default the best plane of a planar molecule such as a base pair), from
#' [mep_points()]. The whole plane is computed, inside the molecule as
#' well, so contours and field lines are continuous; the map is cut at the
#' edge of the grid (`margin` or `extent`). Near a nucleus the potential
#' rises towards the nuclear value, so levels above a few hundred kcal/mol
#' only draw small circles around the atoms. `mask` sets the cores of
#' chosen atoms to `NA` if they should be left out. Use with [addContours()]
#' and [field_lines()].
#'
#' @param mf A converged mean-field object. A part of a complex computed with
#'   ghost atoms gives the potential of that part alone.
#' @param x The molecule that defines the plane (Angstrom).
#' @param spacing,margin Grid spacing and extent beyond the atoms (Angstrom).
#' @param atoms Atoms that define the plane (default all).
#' @param mask Atom numbers of `x` whose cores are set to `NA` (default
#'   none).
#' @param mask_scale Fraction of the van der Waals radius (Bondi) masked.
#' @param extent Half-widths of the box, see [plane_points()].
#' @return An `ouroboros_plane`: a list with the grid coordinates `u`, `v`
#'   (Angstrom), the `value` matrix (length(u) x length(v), Hartree per unit
#'   charge), and the plane's `centre`, `e1`, `e2`, `normal`.
#' @references Bondi A (1964). van der Waals volumes and radii. J Phys Chem
#'   68, 441-451. \doi{10.1021/j100785a001}
#' @export
mep_plane <- function(mf, x, spacing = 0.15, margin = 3, atoms = NULL, mask = NULL,
                      mask_scale = 0.8, extent = NULL) {
  m <- as_molecule(x)
  p <- plane_points(m, spacing = spacing, margin = margin, atoms = atoms, extent = extent)
  u <- sort(unique(p$u)); v <- sort(unique(p$v))
  val <- rep(NA_real_, nrow(p))
  mxyz <- as.matrix(m[mask, c("x", "y", "z"), drop = FALSE])
  msym <- m$symbol[mask]
  keep <- rep(TRUE, nrow(p))
  if (length(msym)) {
    r <- mask_scale * .vdw_radius(msym)
    P <- as.matrix(p[c("x", "y", "z")])
    for (k in seq_along(msym)) {
      keep <- keep & colSums((t(P) - mxyz[k, ])^2) > r[k]^2
    }
  }
  if (any(keep)) val[keep] <- mep_points(mf, p[keep, ])
  pl <- attr(p, "plane")
  structure(c(list(u = u, v = v, value = matrix(val, length(u), length(v))), pl),
            class = "ouroboros_plane")
}

#' @export
print.ouroboros_plane <- function(x, ...) {
  r <- range(x$value, na.rm = TRUE)
  cat(sprintf("<ouroboros_plane> %d x %d points, spacing %.3g A; values %.4g .. %.4g\n",
              length(x$u), length(x$v), diff(x$u[1:2]), r[1], r[2]))
  invisible(x)
}

#' Add contour lines of a plane map
#'
#' Draws contour lines (e.g. equipotential lines of [mep_plane()]) in 3D in
#' their plane, computed with [grDevices::contourLines()], as thin
#' cylinders coloured by level: by default negative levels red (electron
#' rich) and positive blue, darker for larger values, zero grey. Lines can
#' carry their value as a label.
#'
#' @param NGLVieweR An NGLVieweR widget.
#' @param map An `ouroboros_plane`.
#' @param levels Contour levels (units of `map$value`).
#' @param labels Labels of the levels (same length as `levels`), `TRUE` for
#'   the values, or `FALSE`.
#' @param colorScale Colours from the most negative to the most positive
#'   level (the middle colour at zero).
#' @param radius Line radius (Angstrom).
#' @param label_size,label_color Text of the labels.
#' @param min_label_length Only lines at least this long (Angstrom) get a
#'   label.
#' @param name Name of the component.
#' @return The widget.
#' @export
addContours <- function(NGLVieweR, map, levels, labels = TRUE,
                        colorScale = c("#B2182B", "#EF8A62", "#999999", "#67A9CF", "#2166AC"),
                        radius = 0.018, label_size = 0.4, label_color = NULL,
                        min_label_length = 2, name = "contours") {
  .add_action(NGLVieweR, c(list(type = "shape"), .contour_shape(
    map, levels, labels, colorScale, radius, label_size, label_color, min_label_length, name)))
}

#' Field lines in a plane
#'
#' Evenly spaced field lines of the in-plane electric field
#' \eqn{E = -\nabla V}{E = -grad V} of a plane map ([mep_plane()]):
#' starting from seeds in order of decreasing field strength, each line is
#' traced forwards and backwards (second-order Runge-Kutta along the field
#' direction) until it reaches a masked region (`NA`), the edge of the map,
#' a weak field, or the neighbourhood of another line (Jobard and Lefer's
#' evenly spaced streamlines, simplified). Lines run in the direction of
#' the force on a positive charge, from positive towards negative potential.
#'
#' @param map An `ouroboros_plane` of the potential.
#' @param separation Distance between lines (Angstrom).
#' @param step Integration step (Angstrom).
#' @param max_length,min_length Longest and shortest line kept (Angstrom).
#' @param E_min Lines stop where the field is weaker (a.u.).
#' @param stop_points Points where lines end, e.g. the nuclei of the
#'   molecule (a molecule, a data frame with `x`, `y`, `z`, or a 3-column
#'   matrix; Angstrom): every nucleus is a source of the field, and without
#'   this a line traced backwards spirals around it.
#' @param stop_radius Distance from a stop point at which a line ends
#'   (Angstrom).
#' @return A list of data frames, one per line, with the points `x`, `y`,
#'   `z` (Angstrom, in field direction), `u`, `v` and the field strength `E`
#'   (a.u.).
#' @references Jobard B, Lefer W (1997). Creating evenly-spaced streamlines
#'   of arbitrary density. In: Visualization in Scientific Computing '97,
#'   43-55. \doi{10.1007/978-3-7091-6876-9_5}
#' @export
field_lines <- function(map, separation = 0.6, step = 0.05, max_length = 12,
                        min_length = 0.8, E_min = 1e-4, stop_points = NULL,
                        stop_radius = 0.25) {
  u <- map$u; v <- map$v; V <- map$value
  hu <- diff(u[1:2]); hv <- diff(v[1:2])
  nu <- length(u); nv <- length(v)
  Eu <- matrix(NA_real_, nu, nv); Ev <- Eu
  Eu[2:(nu - 1), ] <- -(V[3:nu, ] - V[1:(nu - 2), ]) / (2 * hu / .BOHR)
  Ev[, 2:(nv - 1)] <- -(V[, 3:nv] - V[, 1:(nv - 2)]) / (2 * hv / .BOHR)
  at <- function(F, a, b) {
    fi <- (a - u[1]) / hu; fj <- (b - v[1]) / hv
    i <- floor(fi) + 1; j <- floor(fj) + 1
    if (i < 1 || j < 1 || i >= nu || j >= nv) return(NA_real_)
    di <- fi - (i - 1); dj <- fj - (j - 1)
    (1 - di) * (1 - dj) * F[i, j] + di * (1 - dj) * F[i + 1, j] +
      (1 - di) * dj * F[i, j + 1] + di * dj * F[i + 1, j + 1]
  }
  stops <- NULL
  if (!is.null(stop_points)) {
    S <- if (is.matrix(stop_points)) stop_points else
      as.matrix(as_molecule(stop_points)[c("x", "y", "z")])
    stops <- cbind(sweep(S, 2, map$centre) %*% map$e1, sweep(S, 2, map$centre) %*% map$e2)
  }
  at_stop <- function(a, b) {
    !is.null(stops) && any((stops[, 1] - a)^2 + (stops[, 2] - b)^2 < stop_radius^2)
  }
  dir <- function(a, b) {
    e <- c(at(Eu, a, b), at(Ev, a, b))
    if (anyNA(e)) return(NULL)
    n <- sqrt(sum(e^2))
    if (n < E_min) return(NULL)
    c(e / n, n)
  }
  # occupancy grid: cells of half the separation, holding line ids
  cs <- separation / 2
  gu <- seq(u[1], u[nu] + cs, by = cs); gv <- seq(v[1], v[nv] + cs, by = cs)
  occ <- matrix(0L, length(gu), length(gv))
  cell <- function(a, b) c(floor((a - u[1]) / cs) + 1, floor((b - v[1]) / cs) + 1)
  near_other <- function(a, b, id, reach) {
    c0 <- cell(a, b)
    i <- max(1, c0[1] - reach):min(length(gu), c0[1] + reach)
    j <- max(1, c0[2] - reach):min(length(gv), c0[2] + reach)
    o <- occ[i, j]
    any(o != 0L & o != id)
  }
  trace <- function(a, b, sgn, id) {
    pts <- matrix(c(a, b), 1)
    len <- 0
    repeat {
      d1 <- dir(a, b)
      if (is.null(d1)) break
      d2 <- dir(a + sgn * step / 2 * d1[1], b + sgn * step / 2 * d1[2])
      if (is.null(d2)) break
      a2 <- a + sgn * step * d2[1]; b2 <- b + sgn * step * d2[2]
      if (near_other(a2, b2, id, 0L)) break
      a <- a2; b <- b2
      pts <- rbind(pts, c(a, b))
      if (at_stop(a, b)) break
      len <- len + step
      if (len > max_length / 2) break
    }
    pts
  }
  Emag <- sqrt(Eu^2 + Ev^2)
  seeds <- expand.grid(i = seq(2, nu - 1, by = max(1, round(separation / hu))),
                       j = seq(2, nv - 1, by = max(1, round(separation / hv))))
  seeds$E <- Emag[cbind(seeds$i, seeds$j)]
  seeds <- seeds[is.finite(seeds$E) & seeds$E >= E_min, ]
  seeds <- seeds[order(-seeds$E), ]
  out <- list()
  id <- 0L
  for (k in seq_len(nrow(seeds))) {
    a <- u[seeds$i[k]]; b <- v[seeds$j[k]]
    if (near_other(a, b, -1L, 1L) || at_stop(a, b)) next
    id <- id + 1L
    fw <- trace(a, b, 1, id)
    bw <- trace(a, b, -1, id)
    pts <- rbind(bw[rev(seq_len(nrow(bw))), , drop = FALSE], fw[-1, , drop = FALSE])
    if (nrow(pts) < 2) next
    L <- sum(sqrt(rowSums(diff(pts)^2)))
    if (L < min_length) next
    cc <- t(apply(pts, 1, function(q) cell(q[1], q[2])))
    ok <- cc[, 1] >= 1 & cc[, 1] <= length(gu) & cc[, 2] >= 1 & cc[, 2] <= length(gv)
    occ[cc[ok, , drop = FALSE]] <- id
    xyz <- outer(rep(1, nrow(pts)), map$centre) + outer(pts[, 1], map$e1) +
      outer(pts[, 2], map$e2)
    E <- apply(pts, 1, function(q) sqrt(at(Eu, q[1], q[2])^2 + at(Ev, q[1], q[2])^2))
    out[[length(out) + 1]] <- data.frame(x = xyz[, 1], y = xyz[, 2], z = xyz[, 3],
                                         u = pts[, 1], v = pts[, 2], E = E)
  }
  out
}

#' @rdname field_lines
#' @param NGLVieweR An NGLVieweR widget.
#' @param lines Field lines from `field_lines()`.
#' @param color Line colour.
#' @param radius Line radius (Angstrom).
#' @param head_radius,head_length Arrow heads (Angstrom).
#' @param arrow_spacing Distance between arrow heads along a line
#'   (Angstrom); every line gets at least one, at its middle.
#' @param name Name of the component.
#' @export
addFieldLines <- function(NGLVieweR, lines, color = "#222222", radius = 0.015,
                          head_radius = 0.09, head_length = 0.28, arrow_spacing = 3,
                          name = "field lines") {
  .add_action(NGLVieweR, c(list(type = "shape"), .field_line_shape(
    lines, color, radius, head_radius, head_length, arrow_spacing, name)))
}

# ---- internal helpers -------------------------------------------------------

# A part's density matrix in the basis of the complex: atoms matched by
# position (ghost atoms included), basis functions by atom
.embed_dm <- function(mol, pmol, Dp) {
  X <- mol$atom_coords()
  Y <- pmol$atom_coords()
  sl <- mol$aoslice_by_atom()
  psl <- pmol$aoslice_by_atom()
  idx <- integer()
  for (k in seq_len(nrow(Y))) {
    d <- sqrt(colSums((t(X) - Y[k, ])^2))
    j <- which.min(d)
    if (d[j] > 1e-3) {
      stop("density_difference: atom ", k, " of a part is not an atom of the complex.",
           call. = FALSE)
    }
    na <- sl[j, 4] - sl[j, 3]
    if (psl[k, 4] - psl[k, 3] != na) {
      stop("density_difference: atom ", k, " of a part has a different basis set ",
           "than in the complex.", call. = FALSE)
    }
    if (na > 0) idx <- c(idx, seq(sl[j, 3] + 1, sl[j, 4]))
  }
  if (length(idx) != nrow(Dp)) stop("density_difference: basis functions do not match.",
                                    call. = FALSE)
  D <- matrix(0, mol$nao, mol$nao)
  D[idx, idx] <- Dp
  D
}

# Arrows as cylinders and cones (heads of their own size)
.arrow_shape <- function(P1, P2, color, radius, head_radius, head_length, name) {
  d <- P2 - P1
  L <- sqrt(rowSums(d^2))
  hl <- pmin(head_length, 0.6 * L)
  base <- P2 - d * (hl / pmax(L, 1e-12))
  seg <- function(a, b, r) data.frame(x1 = a[, 1], y1 = a[, 2], z1 = a[, 3],
                                      x2 = b[, 1], y2 = b[, 2], z2 = b[, 3],
                                      color = color, radius = r)
  .shape(cylinders = seg(P1, base, radius), cones = seg(base, P2, head_radius), name = name)
}

# Contour lines of a plane map as cylinders (+ labels) in a shape list
.contour_shape <- function(map, levels, labels = TRUE,
                           colorScale = c("#B2182B", "#EF8A62", "#999999", "#67A9CF",
                                          "#2166AC"),
                           radius = 0.018, label_size = 0.4, label_color = NULL,
                           min_label_length = 2, name = "contours") {
  cl <- grDevices::contourLines(map$u, map$v, map$value, levels = levels)
  top <- max(abs(levels))
  ramp <- grDevices::colorRamp(colorScale)
  col_of <- function(l) {
    rgb <- ramp((l / top + 1) / 2)
    grDevices::rgb(rgb[1], rgb[2], rgb[3], maxColorValue = 255)
  }
  lab <- if (isTRUE(labels)) format(levels) else if (identical(labels, FALSE)) NULL else
    as.character(labels)
  to3 <- function(a, b) outer(rep(1, length(a)), map$centre) + outer(a, map$e1) +
    outer(b, map$e2)
  cyl <- list(); txt <- list()
  for (c1 in cl) {
    P <- to3(c1$x, c1$y)
    n <- nrow(P)
    if (n < 2) next
    col <- col_of(c1$level)
    cyl[[length(cyl) + 1]] <- data.frame(x1 = P[-n, 1], y1 = P[-n, 2], z1 = P[-n, 3],
                                         x2 = P[-1, 1], y2 = P[-1, 2], z2 = P[-1, 3],
                                         color = col, radius = radius)
    L <- sum(sqrt(rowSums(diff(P)^2)))
    if (!is.null(lab) && L >= min_label_length) {
      k <- ceiling(n / 2)
      txt[[length(txt) + 1]] <- data.frame(
        x = P[k, 1], y = P[k, 2], z = P[k, 3] + 0, text = lab[match(c1$level, levels)],
        color = label_color %||% col, size = label_size)
    }
  }
  .shape(cylinders = if (length(cyl)) do.call(rbind, cyl),
         texts = if (length(txt)) do.call(rbind, txt), name = name)
}

# Field lines as cylinders with cone heads
.field_line_shape <- function(lines, color = "#222222", radius = 0.015, head_radius = 0.09,
                              head_length = 0.28, arrow_spacing = 3, name = "field lines") {
  cyl <- list(); h1 <- list(); h2 <- list()
  for (ln in lines) {
    P <- as.matrix(ln[c("x", "y", "z")])
    n <- nrow(P)
    if (n < 2) next
    # every third point: segments of about 0.15 Angstrom
    keep <- unique(c(seq(1, n, by = 3), n))
    Q <- P[keep, , drop = FALSE]
    m <- nrow(Q)
    cyl[[length(cyl) + 1]] <- data.frame(x1 = Q[-m, 1], y1 = Q[-m, 2], z1 = Q[-m, 3],
                                         x2 = Q[-1, 1], y2 = Q[-1, 2], z2 = Q[-1, 3])
    s <- c(0, cumsum(sqrt(rowSums(diff(P)^2))))
    L <- s[n]
    at <- if (L > 2 * arrow_spacing) seq(arrow_spacing / 2, L - head_length, by = arrow_spacing) else L / 2
    for (a in at) {
      tip <- min(L, a + head_length / 2)
      p1 <- sapply(1:3, function(k) stats::approx(s, P[, k], a - head_length / 2)$y)
      p2 <- sapply(1:3, function(k) stats::approx(s, P[, k], tip)$y)
      h1[[length(h1) + 1]] <- p1; h2[[length(h2) + 1]] <- p2
    }
  }
  cyl <- do.call(rbind, cyl)
  cyl$color <- color; cyl$radius <- radius
  cones <- NULL
  if (length(h1)) {
    A <- do.call(rbind, h1); B <- do.call(rbind, h2)
    cones <- data.frame(x1 = A[, 1], y1 = A[, 2], z1 = A[, 3], x2 = B[, 1], y2 = B[, 2],
                        z2 = B[, 3], color = color, radius = head_radius)
  }
  .shape(cylinders = cyl, cones = cones, name = name)
}

# van der Waals radii (Bondi 1964; H 1.20), Angstrom; 2.0 for others
.vdw_radius <- function(symbol) {
  r <- c(H = 1.20, C = 1.70, N = 1.55, O = 1.52, F = 1.47, P = 1.80, S = 1.80, Cl = 1.75,
         Br = 1.85, I = 1.98)
  out <- unname(r[symbol])
  out[is.na(out)] <- 2.0
  out
}

#' Vivid colour scales for a potential on a density surface
#'
#' Chooses the colour domain and the colour scales of an electrostatic
#' potential surface ([addMep()], MEP gallery items) from the values on the
#' surface itself, so that the colours are not mostly the centre colour
#' (white for `"rwb"`, green for `"gaussview"`). Two rules, both measured
#' over the surface area (grid points near `isolevel`, weighted by
#' \eqn{|\nabla\rho|}, i.e. \eqn{\delta(\rho - \rho_0)|\nabla\rho|}):
#'
#' 1. Domain: symmetric about 0 (red = negative), \eqn{\pm} the `probs`
#'    quantile of \eqn{|V|} over the area, so that a few extreme spots (lone
#'    pairs, acidic hydrogens) do not set the scale for the whole surface.
#' 2. Contrast: the colours are resampled at
#'    \eqn{t' = \mathrm{sign}(t)|t|^\gamma}, \eqn{t = V/\mathrm{domain}}, with
#'    \eqn{\gamma} chosen so that the area-median \eqn{|V|} lands halfway out
#'    on the scale (\eqn{\gamma = \log 0.5 / \log(\mathrm{median}/\mathrm{domain})},
#'    limited to 0.3-1; 1 when the median is already halfway or more). The
#'    sign of the potential and the centre at 0 are kept.
#'
#' For the surface itself an opaque or nearly opaque surface (opacity 0.9 or
#' more; a transparent surface over a white background is paler) and a matte
#' material (`material = "matte"`, no white highlight) keep the colours
#' saturated.
#'
#' @param density,potential Cubes of the electron density and of the
#'   potential on the same grid ([density_cube()], [mep_cube()]).
#' @param isolevel Density of the surface (e/bohr^3).
#' @param scales Names of [color_scales()].
#' @param probs Area quantile of \eqn{|V|} used as the domain.
#' @param contrast Resample the scales with the exponent \eqn{\gamma} (rule 2).
#' @param n Number of colours of each resampled scale.
#' @return A list: `domain` (potential units of the cube, \eqn{\pm m}),
#'   `gamma`, `median` (area-median \eqn{|V|}) and `scales` (named list of
#'   colour vectors, lowest value first) for `colorScale` and
#'   [addColorScaleToggle()].
#' @examples
#' \dontrun{
#' rho <- density_cube(mf); pot <- mep_cube(mf)
#' mc <- mep_colors(rho, pot, isolevel = 0.001)
#' NGLVieweR_mole(mf) |>
#'   addMep(mf, colorScale = mc$scales$rwb, domain = mc$domain, material = "matte") |>
#'   addColorScaleToggle(mc$scales)
#' }
#' @export
mep_colors <- function(density, potential, isolevel = 0.001, scales = c("rwb", "gaussview"),
                       probs = 0.95, contrast = TRUE, n = 33L) {
  r <- density$data
  v <- potential$data
  if (!identical(dim(r), dim(v))) stop("density and potential need the same grid.", call. = FALSE)
  h <- sqrt(colSums(as.matrix(density$axes)^2))
  grad <- function(k) {
    m <- dim(r)[k]
    lo <- function(i) { l <- rep(list(TRUE), 3); l[[k]] <- i; l }
    D <- array(0, dim(r))
    val <- (do.call(`[`, c(list(r), lo(3:m))) - do.call(`[`, c(list(r), lo(1:(m - 2))))) / (2 * h[k])
    do.call(`[<-`, c(list(D), lo(2:(m - 1)), list(value = val)))
  }
  g <- sqrt(grad(1)^2 + grad(2)^2 + grad(3)^2)
  near <- abs(r - isolevel) < 0.1 * isolevel & g > 0
  if (sum(near) < 10) near <- abs(r - isolevel) < 0.25 * isolevel
  a <- abs(v[near])
  w <- if (any(g[near] > 0)) g[near] else rep(1, length(a))
  if (!length(a)) stop("no grid points near the isolevel.", call. = FALSE)
  m <- .wquantile(a, w, probs)
  med <- .wquantile(a, w, 0.5)
  gamma <- 1
  if (isTRUE(contrast) && m > 0 && med > 0 && med / m < 0.5) {
    gamma <- min(1, max(0.3, log(0.5) / log(med / m)))
  }
  t <- seq(-1, 1, length.out = n)
  tt <- (sign(t) * abs(t)^gamma + 1) / 2
  out <- lapply(scales, function(sc) {
    ramp <- grDevices::colorRamp(color_scale(sc, "potential"), space = "Lab")
    grDevices::rgb(pmin(pmax(ramp(tt), 0), 255), maxColorValue = 255)
  })
  list(domain = c(-m, m), gamma = gamma, median = med, scales = stats::setNames(out, scales))
}

# Weighted quantile (lower), x and w of equal length
.wquantile <- function(x, w, p) {
  o <- order(x)
  cw <- cumsum(w[o]) / sum(w)
  x[o][pmin(length(x), findInterval(p, cw, left.open = TRUE) + 1L)]
}
