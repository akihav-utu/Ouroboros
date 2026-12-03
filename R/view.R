# Default view of NGLVieweR_mole() widgets: orientation from the atoms and
# the visible isosurfaces, a three-quarter tilt by default, and a zoom that
# fills a fraction of the viewer with them.
#
# NGLVieweR_mole() stores the atoms and the view settings in the R-only
# element w$ouroboros_view (not sent to the browser); addMole() and addCube()
# add atoms and isosurface points to it. Before the widget is rendered, its
# preRenderHook (.finalise_view) computes the basis and the fit and puts only
# those into w$x$ouroboros$view.

# Padding (Angstrom) around atom centres for the fit: about the drawn radius
# of ball+stick atoms plus a little space
.view_atom_pad <- 0.7

.view_presets <- c("three-quarter", "face", "edge", "spread")

# Points of the isosurface shell of a cube (Angstrom): grid points inside the
# surface (value >= isolevel, or <= -isolevel) with a neighbour outside.
# At most `max_points` are kept (every k-th point).
.cube_shell_points <- function(cube, isolevel, sign = "both", max_points = 4000) {
  if (!inherits(cube, "ouroboros_cube")) {
    cube <- tryCatch(read_cube(cube), error = function(e) NULL)
    if (is.null(cube)) return(NULL)
  }
  d <- cube$data
  if (length(dim(d)) == 4) d <- d[, , , 1]
  if (length(dim(d)) != 3) return(NULL)
  iso <- abs(isolevel)
  inside <- switch(sign, positive = d >= iso, negative = d <= -iso, abs(d) >= iso)
  if (!any(inside)) return(NULL)
  n <- dim(inside)
  shift <- function(a, ax, by) {
    idx <- lapply(n, seq_len)
    idx[[ax]] <- pmin(pmax(seq_len(n[ax]) + by, 1L), n[ax])
    do.call(`[`, c(list(a), idx, drop = FALSE))
  }
  outside_nb <- !shift(inside, 1, 1) | !shift(inside, 1, -1) | !shift(inside, 2, 1) |
    !shift(inside, 2, -1) | !shift(inside, 3, 1) | !shift(inside, 3, -1)
  shell <- which(inside & outside_nb, arr.ind = TRUE)
  if (!nrow(shell)) shell <- which(inside, arr.ind = TRUE)
  if (nrow(shell) > max_points) shell <- shell[unique(round(seq(1, nrow(shell), length.out = max_points))), , drop = FALSE]
  ijk <- shell - 1
  xyz <- sweep(ijk %*% cube$axes, 2, cube$origin, "+")
  xyz * 0.52917721067                                          # Bohr -> Angstrom
}

# Drawn atom radius (Angstrom) of an NGL representation, for the zoom fit:
# ball+stick radiusSize (0.15) x aspectRatio (2), licorice radiusSize,
# spacefill about a van der Waals radius; others the old fixed padding
.atom_radius <- function(representation, param = list()) {
  if (!is.character(representation) || !length(representation)) return(.view_atom_pad)
  if (length(representation) > 1) {
    return(max(vapply(representation, .atom_radius, 0, param = param)))
  }
  rs <- param$radiusSize %||% 0.15
  switch(representation,
         "ball+stick" = rs * (param$aspectRatio %||% 2),
         licorice = rs,
         line = 0.1,
         spacefill = param$radiusSize %||% 1.8,
         .view_atom_pad)
}

# NGL's van der Waals radii (Angstrom) by atomic number (the spacefill
# representation draws atoms with these, radiusType "vdw", scale 1)
.ngl_vdw <- c(1.1,1.4,1.81,1.53,1.92,1.7,1.55,1.52,1.47,1.54,2.27,1.73,1.84,2.1,1.8,1.8,1.75,1.88,2.75,2.31,2.3,2.15,2.05,2.05,2.05,2.05,2,2,2,2.1,1.87,2.11,1.85,1.9,1.83,2.02,3.03,2.49,2.4,2.3,2.15,2.1,2.05,2.05,2,2.05,2.1,2.2,2.2,1.93,2.17,2.06,1.98,2.16,3.43,2.68,2.5,2.48,2.47,2.45,2.43,2.42,2.4,2.38,2.37,2.35,2.33,2.32,2.3,2.28,2.27,2.25,2.2,2.1,2.05,2,2,2.05,2.1,2.05,1.96,2.02,2.07,1.97,2.02,2.2,3.48,2.83,2,2.4,2,2.3,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2)

# Drawn atom radii per atom for a representation
.atom_radii <- function(representation, symbols, param = list()) {
  if (identical(representation, "spacefill") && is.null(param$radiusSize) &&
      (is.null(param$radiusType) || identical(param$radiusType, "vdw"))) {
    z <- match(.normalise_symbol(symbols), .element_symbols)
    r <- .ngl_vdw[z]
    r[is.na(r)] <- 2
    return(r * (param$radiusScale %||% 1))
  }
  rep(.atom_radius(representation, param), length(symbols))
}

# Settings stored by NGLVieweR_mole()
.view_setup <- function(w, m, orient, rotate, view, tilt, fill, pad = .view_atom_pad) {
  basis <- NULL
  if (is.numeric(view)) {
    # a view basis given by the caller: used as it is (turned by rotate),
    # only the zoom fit is computed
    basis <- .as_view_basis(view)
    if (!is.null(rotate)) basis <- .rotate_basis(basis, rotate)
    view <- "three-quarter"
    rotate <- NULL
  } else {
    view <- match.arg(view, .view_presets)
  }
  if (!is.numeric(fill) || fill <= 0 || fill > 1) stop("'fill' must be in (0, 1].", call. = FALSE)
  w$ouroboros_view <- list(atoms = as.matrix(m[c("x", "y", "z")]), symbols = m$symbol,
                           objects = list(),
                           extras = list(),
                           orient = isTRUE(orient), rotate = rotate, view = view,
                           tilt = if (identical(tilt, "auto")) "auto" else as.numeric(tilt),
                           fill = as.numeric(fill), pad = as.numeric(pad), basis = basis)
  w$preRenderHook <- .finalise_view
  w
}

# A view basis from a 3 x 3 matrix (columns: the directions shown along the
# screen x, y and z axes) or the 16 numbers of the 4 x 4 matrix as stored
.as_view_basis <- function(view) {
  B <- if (is.matrix(view) && all(dim(view) == 3)) view
       else if (length(view) == 16) matrix(as.numeric(view), 4)[1:3, 1:3]
       else stop("a numeric 'view' must be a 3 x 3 matrix or 16 numbers (a 4 x 4 matrix).",
                 call. = FALSE)
  if (any(!is.finite(B)) || max(abs(crossprod(B) - diag(3))) > 1e-6) {
    stop("a numeric 'view' must be an orthonormal basis.", call. = FALSE)
  }
  c(B[, 1], 0, B[, 2], 0, B[, 3], 0, 0, 0, 0, 1)
}

.view_add_atoms <- function(w, m) {
  if (!is.null(w$ouroboros_view)) {
    w$ouroboros_view$atoms <- rbind(w$ouroboros_view$atoms, as.matrix(m[c("x", "y", "z")]))
    w$ouroboros_view$symbols <- c(w$ouroboros_view$symbols, m$symbol)
  }
  w
}

.view_add_object <- function(w, name, points) {
  if (!is.null(w$ouroboros_view) && !is.null(points) && nrow(points)) {
    w$ouroboros_view$objects[[name]] <- points
  }
  w
}

# Basis (column-major 4 x 4, as NGL's viewerControls.align() takes it) from
# the principal axes of weighted points: longest axis horizontal, shortest
# towards the viewer
.basis_from_points <- function(groups) {
  groups <- Filter(function(p) !is.null(p) && nrow(p) > 0, groups)
  w <- unlist(lapply(groups, function(p) rep(1 / nrow(p), nrow(p))))
  X <- do.call(rbind, groups)
  if (nrow(X) < 2) return(NULL)
  mu <- colSums(X * w) / sum(w)
  Xc <- sweep(X, 2, mu)
  C <- crossprod(Xc * sqrt(w))
  e <- eigen(C, symmetric = TRUE)$vectors
  fix <- function(v) if (v[which.max(abs(v))] < 0) -v else v
  e1 <- fix(e[, 1])
  e2 <- fix(e[, 2])
  e3 <- c(e1[2] * e2[3] - e1[3] * e2[2], e1[3] * e2[1] - e1[1] * e2[3],
          e1[1] * e2[2] - e1[2] * e2[1])
  c(e1, 0, e2, 0, e3, 0, 0, 0, 0, 1)
}

# Lopsided surfaces: principal axes ignore which way a surface leans. When
# the centroid of the visible surfaces (each surface weighted equally) lies
# clearly off the atoms' centre (more than `off` = 0.3 times the surfaces'
# rms radius about it; single hybrids 0.39-0.52, a centred pair of lobes
# beside water 0.21), that direction becomes screen x, pointing right. Screen
# x is the axis of the three-quarter tilt, so the tilt cannot foreshorten it.
# Screen y is the main axis, across it, of the atoms and surfaces together
# (weighted as in .basis_from_points()), so a flat molecule stays face-on.
# E.g. a single sp hybrid: its lobe is wider than long, so its axis is the
# shortest principal axis and would otherwise be the viewing direction.
.lopsided_basis <- function(b, atoms, objs, off = 0.3) {
  objs <- Filter(function(p) !is.null(p) && nrow(p) > 0, objs)
  if (!length(objs)) return(b)
  c0 <- colMeans(atoms)
  D <- colMeans(do.call(rbind, lapply(objs, colMeans))) - c0
  X <- do.call(rbind, objs)
  size <- sqrt(mean(rowSums(sweep(X, 2, c0)^2)))
  nd <- sqrt(sum(D^2))
  if (!(size > 0) || nd <= off * size) return(b)
  u <- D / nd
  groups <- c(list(atoms), objs)
  w <- unlist(lapply(groups, function(p) rep(1 / nrow(p), nrow(p))))
  A <- do.call(rbind, groups)
  mu <- colSums(A * w) / sum(w)
  C <- crossprod(sweep(A, 2, mu) * sqrt(w))
  P <- diag(3) - tcrossprod(u)
  e2 <- eigen(P %*% C %*% P, symmetric = TRUE)$vectors[, 1]
  e2 <- e2 - sum(e2 * u) * u; e2 <- e2 / sqrt(sum(e2^2))
  if (e2[which.max(abs(e2))] < 0) e2 <- -e2
  e3 <- c(u[2] * e2[3] - u[3] * e2[2], u[3] * e2[1] - u[1] * e2[3], u[1] * e2[2] - u[2] * e2[1])
  c(u, 0, e2, 0, e3, 0, 0, 0, 0, 1)
}

# Tilt of the three-quarter view: 45 degrees when the molecule is flat along
# the viewing direction and the isosurfaces reach out on both sides of its
# plane (pi orbitals, density changes above and below a planar molecule),
# so that the lobes underneath are seen too; 25 degrees otherwise.
.auto_tilt <- function(b, atoms, objs, flat = 0.2, reach = 0.5) {
  if (!length(objs)) return(25)
  n <- matrix(b, 4)[1:3, 3]                       # viewing axis before the tilt
  za <- atoms %*% n
  if (diff(range(za)) / 2 > flat) return(25)
  z0 <- mean(za)
  zs <- unlist(lapply(objs, function(p) p %*% n)) - z0
  if (min(zs) < -reach && max(zs) > reach) 45 else 25
}

# "spread" view of a molecule (atoms only): the main axis vertical, seen from
# 20 degrees above the plane across it (as the tetrahedral hybrids; a free
# elevation of 10-35 degrees flattened methane and ammonia), with the azimuth
# that maximises the smallest on-screen distance between two atoms (the rule
# of polyhedron_basis() in demo/atomic_orbitals.R). The main axis:
# for a symmetric top its unique axis (cyclohexane C3, ferrocene C5), for a
# spherical top one bond (an outermost atom: SF6 C4, methane C3), otherwise
# the middle principal axis (screen y of the face-on view, so the search is a
# turn about screen y). Its sign: the lone end up (positive third moment,
# e.g. N of ammonia, O of acetone). Returns NULL for planar or linear
# molecules (rms distance from the best plane below `flat` Angstrom) and for
# more than `max_atoms` atoms, which keep the three-quarter view.
.spread_basis <- function(atoms, flat = 0.1, tol = 0.1, elev = c(20, 20),
                          max_atoms = 200) {
  n <- nrow(atoms)
  if (is.null(atoms) || n < 3 || n > max_atoms) return(NULL)
  X <- sweep(atoms, 2, colMeans(atoms))
  e <- eigen(crossprod(X) / n, symmetric = TRUE)
  l <- e$values
  if (l[2] < 1e-6 || sqrt(max(l[3], 0)) < flat) return(NULL)
  E <- e$vectors
  up <- if ((l[1] - l[3]) / l[1] < tol) X[which.max(rowSums(X^2)), ]       # spherical
        else if ((l[1] - l[2]) / l[1] < tol) E[, 3]                          # oblate
        else if ((l[2] - l[3]) / l[2] < tol) E[, 1]                          # prolate
        else E[, 2]
  up <- up / sqrt(sum(up^2))
  if (sum((X %*% up)^3) < -1e-8) up <- -up
  cross <- function(a, b) c(a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3],
                            a[1] * b[2] - a[2] * b[1])
  # azimuth 0: the face-on viewing direction (or the longest axis)
  ref <- E[, 3]
  if (abs(sum(ref * up)) > 0.99) ref <- E[, 1]
  a <- ref - sum(ref * up) * up; a <- a / sqrt(sum(a^2))
  bb <- cross(up, a)
  basis <- function(el, az) {
    v <- cospi(el / 180) * (cospi(az / 180) * a + sinpi(az / 180) * bb) + sinpi(el / 180) * up
    e2 <- up - sum(up * v) * v; e2 <- e2 / sqrt(sum(e2^2))
    cbind(cross(e2, v), e2, v)
  }
  score <- function(el, az) {
    q <- X %*% basis(el, az)[, 1:2]
    # ties: the elevation nearest 20 degrees, then the smallest azimuth
    min(stats::dist(q)) - 1e-4 * abs(el - 20) - 1e-5 * min(az %% 360, 360 - az %% 360)
  }
  best <- c(20, 0); top <- -Inf
  for (el in seq(elev[1], elev[2], by = 5)) for (az in seq(0, 356, by = 4)) {
    sc <- score(el, az)
    if (sc > top) { top <- sc; best <- c(el, az) }
  }
  b0 <- best
  for (el in seq(max(elev[1], b0[1] - 4), min(elev[2], b0[1] + 4), by = 1)) {
    for (az in seq(b0[2] - 3, b0[2] + 3, by = 1)) {
      sc <- score(el, az)
      if (sc > top) { top <- sc; best <- c(el, az) }
    }
  }
  B <- basis(best[1], best[2])
  c(B[, 1], 0, B[, 2], 0, B[, 3], 0, 0, 0, 0, 1)
}

# Points for the exact zoom fit in the browser: screen coordinates relative
# to the fit centre and the drawn radius, flattened (x, y, z, r, ...). With
# perspective, the nearest points look largest, so the hook takes the camera
# distance at which the outermost point (radius included) just reaches the
# fill fraction. Large sets are thinned to the points that can be outermost.
.fit_points <- function(q, r, max_points = 600) {
  if (!nrow(q)) return(numeric())
  if (nrow(q) > max_points) {
    score <- pmax(abs(q[, 1]), abs(q[, 2])) + r + 0.4 * q[, 3]
    k <- order(score, decreasing = TRUE)[seq_len(max_points)]
    q <- q[k, , drop = FALSE]; r <- r[k]
  }
  round(as.vector(rbind(t(q), r)), 4)
}

# Names of components hidden at the start by addVisibilityToggle(visible = FALSE)
.hidden_names <- function(w) {
  acts <- w$x$ouroboros$actions
  unlist(lapply(acts, function(a) if (identical(a$type, "toggle") && isFALSE(a$visible))
    as.character(a$names)))
}

# Basis, fit and tilt for atoms, isosurface point sets (orientation and
# zoom) and extra point sets (zoom only, e.g. shapes)
.view_compute <- function(atoms, objs = list(), extras = list(), orient = TRUE,
                          view = "three-quarter", tilt = "auto", rotate = NULL, fill = 0.9,
                          basis = NULL, pad = .view_atom_pad, styles = NULL) {
  identity4 <- c(1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1)
  objs <- Filter(function(p) !is.null(p) && nrow(p) > 0, objs)
  extras <- Filter(function(p) !is.null(p) && nrow(p) > 0, extras)
  if (is.null(atoms) || !nrow(atoms)) {
    atoms <- if (length(objs)) matrix(colMeans(do.call(rbind, objs)), 1) else matrix(0, 1, 3)
  }
  # three-quarter: axes of the atoms and the visible isosurfaces together;
  # face and edge: axes of the molecule itself (face-on is the earlier default)
  # a fixed basis (e.g. a gallery item's own view) is used as given: only
  # the zoom fit is computed for it
  fixed <- !is.null(basis)
  # spread: molecules without surfaces; others (planar, linear, surfaces)
  # get the three-quarter view
  spread <- NULL
  if (!fixed && orient && view == "spread" && !length(objs)) spread <- .spread_basis(atoms)
  if (view == "spread") view <- "three-quarter"
  b <- if (fixed) as.numeric(basis) else if (!is.null(spread)) spread else if (orient) {
    if (view == "three-quarter") .basis_from_points(c(list(atoms), unname(objs)))
    else .basis_from_points(list(atoms))
  }
  if (!fixed && is.null(spread) && !is.null(b) && view == "three-quarter") {
    b <- .lopsided_basis(b, atoms, objs)
  }
  tilt_used <- NULL
  if (!fixed && is.null(spread) && !is.null(b)) {
    if (view == "three-quarter") {
      tilt_used <- if (identical(tilt, "auto")) .auto_tilt(b, atoms, objs) else tilt
      b <- .rotate_basis(b, c(tilt_used, 0, 0))
    } else if (view == "edge") {
      b <- .rotate_basis(b, c(90, 0, 0))
    }
  }
  if (!fixed && !is.null(rotate)) b <- .rotate_basis(if (is.null(b)) identity4 else b, rotate)
  B <- matrix(if (is.null(b)) identity4 else b, 4)[1:3, 1:3]
  pa <- atoms %*% B
  pad <- rep_len(pad, nrow(pa))                     # one radius per atom, or one for all
  lo <- apply(pa - pad, 2, min)
  hi <- apply(pa + pad, 2, max)
  qs <- lapply(c(objs, extras), function(p) p %*% B)
  for (q in qs) {
    lo <- pmin(lo, apply(q, 2, min))
    hi <- pmax(hi, apply(q, 2, max))
  }
  mid <- (lo + hi) / 2
  allq <- sweep(do.call(rbind, c(list(pa), qs)), 2, mid)
  radii <- c(pad, rep(0, nrow(allq) - nrow(pa)))
  fit <- list(center = as.vector(B %*% mid), half = as.vector((hi - lo) / 2),
              fill = fill, points = I(.fit_points(allq, radii)))
  # other drawing styles (addStyleToggle()): the same points with their
  # radii, so that the zoom follows the style shown
  if (length(styles)) {
    fit$styles <- lapply(styles, function(r) {
      I(.fit_points(allq, c(rep_len(r, nrow(pa)), rep(0, nrow(allq) - nrow(pa)))))
    })
  }
  list(basis = b, tilt_used = tilt_used, fit = fit)
}

# Points of a shape action or component (cylinder/arrow/cone ends, sphere
# and text positions), as a 3-column matrix
.shape_points <- function(sh) {
  trip <- function(v) if (length(v) >= 3) matrix(as.numeric(v), ncol = 3, byrow = TRUE)
  pts <- list()
  for (k in c("cylinders", "arrows", "cones")) {
    if (!is.null(sh[[k]])) pts <- c(pts, list(trip(sh[[k]]$p1), trip(sh[[k]]$p2)))
  }
  for (k in c("spheres", "texts")) if (!is.null(sh[[k]])) pts <- c(pts, list(trip(sh[[k]]$position)))
  pts <- Filter(Negate(is.null), pts)
  if (length(pts)) do.call(rbind, pts)
}

.view_add_extra <- function(w, name, points) {
  if (!is.null(w$ouroboros_view) && !is.null(points) && nrow(points)) {
    w$ouroboros_view$extras[[name %||% paste0("shape", length(w$ouroboros_view$extras) + 1)]] <- points
  }
  w
}

# Per-atom radii of the styles of a style toggle (NULL without one)
.style_radii <- function(s) {
  if (is.null(s$styles) || is.null(s$symbols)) return(NULL)
  stats::setNames(lapply(s$styles, function(st) .atom_radii(st, s$symbols)), s$styles)
}

# Compute the basis and the zoom fit; called by the widget's preRenderHook.
# A "focus" action (addBindingSite()) sets its own zoom, so no fit then.
.finalise_view <- function(w) {
  s <- w$ouroboros_view
  if (is.null(s)) return(w)
  hidden <- .hidden_names(w)
  objs <- s$objects[setdiff(names(s$objects), hidden)]
  extras <- s$extras[setdiff(names(s$extras), hidden)]
  v <- .view_compute(s$atoms, unname(objs), unname(extras), s$orient, s$view, s$tilt,
                     s$rotate, s$fill, basis = s$basis, pad = s$pad %||% .view_atom_pad,
                     styles = .style_radii(s))
  focus <- any(vapply(w$x$ouroboros$actions, function(a) identical(a$type, "focus"), NA))
  view <- w$x$ouroboros$view %||% list()
  view$basis <- if (!is.null(v$basis)) I(v$basis)
  view$fit <- if (!focus) v$fit
  view$tilt_used <- v$tilt_used
  view$objects <- NULL
  w$x$ouroboros$view <- view
  w
}
