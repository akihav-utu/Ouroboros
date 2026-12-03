# Demo: galleries of hydrogen-like atomic orbitals (s to g) and hybrid
# orbitals, drawn with Ouroboros/NGLVieweR. No PySCF needed: the orbitals
#   psi_nlm(r) = R_nl(r) Y_lm(theta, phi)
# are evaluated analytically on a grid (atomic units, nuclear charge Z) and
# shown as cubes with addCube(). Y_lm are real spherical harmonics (no
# Condon-Shortley phase, so p_x is positive along +x). Each isosurface
# encloses 90% of the probability (|psi| > c with integral of psi^2 = 0.9).
#
# Writes hydrogen_orbitals_spd.html, hydrogen_orbitals_fg.html and
# hybrid_orbitals.html (self-contained, needs pandoc) to R's temporary
# directory (tempdir()) and opens them in the browser.
# Run: demo("atomic_orbitals", package = "Ouroboros")

library(Ouroboros)
library(htmltools)

BOHR <- 0.52917721092   # Angstrom per Bohr (pyscf.data.nist.BOHR)

# ---- hydrogen-like orbitals -------------------------------------------------

# Generalised Laguerre polynomial L_k^alpha(x) by recurrence
laguerre <- function(k, alpha, x) {
  if (k == 0) return(rep(1, length(x)))
  L0 <- rep(1, length(x))
  L1 <- 1 + alpha - x
  if (k == 1) return(L1)
  for (j in 1:(k - 1)) {
    L2 <- ((2 * j + 1 + alpha - x) * L1 - (j + alpha) * L0) / (j + 1)
    L0 <- L1
    L1 <- L2
  }
  L1
}

# Radial function R_nl(r), normalised: integral R^2 r^2 dr = 1. Phase: the
# outermost part is positive (factor (-1)^(n-l-1); the Laguerre form is
# positive at the nucleus). Then the outer lobes follow the sign of Y_lm, as
# in textbook pictures, and a hybrid such as (s + p_z)/sqrt(2) has its large,
# positive lobe along +z. With the other phase the 2s (and 3p) are negative
# outside, and the large lobe of s + p_z is negative and points along -z.
radial <- function(n, l, r, Z = 1) {
  rho <- 2 * Z * r / n
  N <- sqrt((2 * Z / n)^3 * factorial(n - l - 1) / (2 * n * factorial(n + l)))
  (-1)^(n - l - 1) * N * exp(-rho / 2) * rho^l * laguerre(n - l - 1, 2 * l + 1, rho)
}

# Associated Legendre P_l^m(x), m >= 0, without the Condon-Shortley phase
legendre <- function(l, m, x) {
  dfact <- if (m == 0) 1 else prod(seq(1, 2 * m - 1, by = 2))   # (2m - 1)!!
  pmm <- dfact * (1 - x^2)^(m / 2)
  if (l == m) return(pmm)
  pm1 <- x * (2 * m + 1) * pmm
  if (l == m + 1) return(pm1)
  for (ll in (m + 2):l) {
    p <- ((2 * ll - 1) * x * pm1 - (ll + m - 1) * pmm) / (ll - m)
    pmm <- pm1
    pm1 <- p
  }
  pm1
}

# Real spherical harmonic Y_lm at Cartesian points
real_ylm <- function(l, m, x, y, z) {
  r <- sqrt(x^2 + y^2 + z^2)
  ct <- ifelse(r > 0, z / r, 1)
  phi <- atan2(y, x)
  am <- abs(m)
  N <- sqrt((2 * l + 1) / (4 * pi) * factorial(l - am) / factorial(l + am))
  P <- legendre(l, am, ct)
  if (m == 0) N * P else if (m > 0) sqrt(2) * N * P * cos(am * phi) else
    sqrt(2) * N * P * sin(am * phi)
}

# Names of the real orbitals (polynomial in x, y, z), l = 0..4
orbital_names <- list(
  "0" = c("0" = "s"),
  "1" = c("-1" = "p<sub>y</sub>", "0" = "p<sub>z</sub>", "1" = "p<sub>x</sub>"),
  "2" = c("-2" = "d<sub>xy</sub>", "-1" = "d<sub>yz</sub>", "0" = "d<sub>z&sup2;</sub>",
          "1" = "d<sub>xz</sub>", "2" = "d<sub>x&sup2;&minus;y&sup2;</sub>"),
  "3" = c("-3" = "f<sub>y(3x&sup2;&minus;y&sup2;)</sub>", "-2" = "f<sub>xyz</sub>",
          "-1" = "f<sub>yz&sup2;</sub>", "0" = "f<sub>z&sup3;</sub>",
          "1" = "f<sub>xz&sup2;</sub>", "2" = "f<sub>z(x&sup2;&minus;y&sup2;)</sub>",
          "3" = "f<sub>x(x&sup2;&minus;3y&sup2;)</sub>"),
  "4" = c("-4" = "g<sub>xy(x&sup2;&minus;y&sup2;)</sub>", "-3" = "g<sub>zy(3x&sup2;&minus;y&sup2;)</sub>",
          "-2" = "g<sub>z&sup2;xy</sub>", "-1" = "g<sub>z&sup3;y</sub>", "0" = "g<sub>z&#8308;</sub>",
          "1" = "g<sub>z&sup3;x</sub>", "2" = "g<sub>z&sup2;(x&sup2;&minus;y&sup2;)</sub>",
          "3" = "g<sub>zx(x&sup2;&minus;3y&sup2;)</sub>",
          "4" = "g<sub>x&#8308;&minus;6x&sup2;y&sup2;+y&#8308;</sub>"))
orbital_name <- function(n, l, m) paste0(n, orbital_names[[as.character(l)]][[as.character(m)]])

# Radius (Bohr) that holds probability p of the radial distribution
radius_containing <- function(n, l, p = 0.995, Z = 1) {
  r <- seq(0, 6 * n^2 / Z, length.out = 20000)
  P <- cumsum(radial(n, l, r, Z)^2 * r^2) * (r[2] - r[1])
  r[which(P >= p)[1]]
}

# Grid around the nucleus: half-width L (Bohr), npts points per axis
make_grid <- function(L, npts) {
  g <- seq(-L, L, length.out = npts)
  xyz <- expand.grid(x = g, y = g, z = g)   # x fastest
  list(g = g, h = g[2] - g[1], xyz = xyz, L = L, n = npts)
}

# ouroboros_cube from values on the grid (x fastest, as from expand.grid)
as_cube <- function(values, grid, title) {
  structure(list(
    comment = c(title, "Ouroboros demo: hydrogen-like orbital"),
    origin = rep(-grid$L, 3), axes = diag(grid$h, 3), n = rep(grid$n, 3),
    data = array(values, rep(grid$n, 3)), values = NULL,
    atomic_number = 1L, nuclear_charge = 1,
    molecule = molecule("H", 0, 0, 0, title = title)),
    class = "ouroboros_cube")
}

# psi_nlm on a grid; coef = named combination for hybrids
psi_on_grid <- function(grid, terms, Z = 1) {
  x <- grid$xyz$x; y <- grid$xyz$y; z <- grid$xyz$z
  r <- sqrt(x^2 + y^2 + z^2)
  out <- 0
  for (t in terms) {
    out <- out + t$c * radial(t$n, t$l, r, Z) * real_ylm(t$l, t$m, x, y, z)
  }
  out
}

# Isovalue whose surface encloses fraction p of the probability on the grid
prob_isolevel <- function(values, p = 0.9) {
  v <- sort(abs(values), decreasing = TRUE)
  cum <- cumsum(v^2)
  v[which(cum >= p * cum[length(cum)])[1]]
}

# ---- hybrid orbitals ----------------------------------------------------------
# Each hybrid is a normalised combination of same-shell orbitals, given as
# (l, m, coefficient). Real orbitals: p_x m = 1, p_y m = -1, p_z m = 0;
# d_z2 m = 0, d_x2-y2 m = 2, d_xy m = -2, d_xz m = 1, d_yz m = -1.

h <- function(...) {
  x <- list(...)
  lapply(x, function(t) list(l = t[1], m = t[2], c = t[3]))
}
s3 <- sqrt(3); s2 <- sqrt(2); s6 <- sqrt(6); s12 <- sqrt(12)
tet <- list(c(1, 1, 1), c(1, -1, -1), c(-1, 1, -1), c(-1, -1, 1))
hybrid_sets <- list(
  sp = list(n = 2, geometry = "linear", hybrids = list(
    h(c(0, 0, 1 / s2), c(1, 0, 1 / s2)), h(c(0, 0, 1 / s2), c(1, 0, -1 / s2)))),
  sp2 = list(n = 2, geometry = "trigonal planar", hybrids = lapply(c(0, 120, 240), function(a) {
    a <- a * pi / 180
    h(c(0, 0, 1 / s3), c(1, 1, sqrt(2 / 3) * cos(a)), c(1, -1, sqrt(2 / 3) * sin(a)))
  })),
  sp3 = list(n = 2, geometry = "tetrahedral", hybrids = lapply(tet, function(d)
    h(c(0, 0, 1 / 2), c(1, 1, d[1] / 2), c(1, -1, d[2] / 2), c(1, 0, d[3] / 2)))),
  sd3 = list(n = 3, geometry = "tetrahedral (s + d_xy, d_xz, d_yz)", hybrids = lapply(tet, function(d)
    h(c(0, 0, 1 / 2), c(2, -1, d[2] * d[3] / 2), c(2, 1, d[1] * d[3] / 2),
      c(2, -2, d[1] * d[2] / 2)))),
  dsp2 = list(n = 3, geometry = "square planar", hybrids = list(
    h(c(0, 0, 1 / 2), c(1, 1, 1 / s2), c(2, 2, 1 / 2)),
    h(c(0, 0, 1 / 2), c(1, 1, -1 / s2), c(2, 2, 1 / 2)),
    h(c(0, 0, 1 / 2), c(1, -1, 1 / s2), c(2, 2, -1 / 2)),
    h(c(0, 0, 1 / 2), c(1, -1, -1 / s2), c(2, 2, -1 / 2)))),
  sp3d = list(n = 3, geometry = "trigonal bipyramidal", hybrids = c(
    lapply(c(0, 120, 240), function(a) {
      a <- a * pi / 180
      h(c(0, 0, 1 / s3), c(1, 1, sqrt(2 / 3) * cos(a)), c(1, -1, sqrt(2 / 3) * sin(a)))
    }),
    list(h(c(1, 0, 1 / s2), c(2, 0, 1 / s2)), h(c(1, 0, -1 / s2), c(2, 0, 1 / s2))))),
  sp3d2 = list(n = 3, geometry = "octahedral", hybrids = list(
    h(c(0, 0, 1 / s6), c(1, 0, 1 / s2), c(2, 0, 1 / s3)),
    h(c(0, 0, 1 / s6), c(1, 0, -1 / s2), c(2, 0, 1 / s3)),
    h(c(0, 0, 1 / s6), c(1, 1, 1 / s2), c(2, 0, -1 / s12), c(2, 2, 1 / 2)),
    h(c(0, 0, 1 / s6), c(1, 1, -1 / s2), c(2, 0, -1 / s12), c(2, 2, 1 / 2)),
    h(c(0, 0, 1 / s6), c(1, -1, 1 / s2), c(2, 0, -1 / s12), c(2, 2, -1 / 2)),
    h(c(0, 0, 1 / s6), c(1, -1, -1 / s2), c(2, 0, -1 / s12), c(2, 2, -1 / 2)))))

# Lobe directions of each set (unit vectors, one per hybrid, same order as
# the hybrids; sd3 also has the opposite lobes, "back")
unit <- function(v) v / sqrt(sum(v^2))
hybrid_dirs <- list(
  sp = list(c(0, 0, 1), c(0, 0, -1)),
  sp2 = lapply(c(0, 120, 240), function(a) c(cospi(a / 180), sinpi(a / 180), 0)),
  sp3 = lapply(tet, unit),
  sd3 = lapply(tet, unit),
  dsp2 = list(c(1, 0, 0), c(-1, 0, 0), c(0, 1, 0), c(0, -1, 0)),
  sp3d = c(lapply(c(0, 120, 240), function(a) c(cospi(a / 180), sinpi(a / 180), 0)),
           list(c(0, 0, 1), c(0, 0, -1))),
  sp3d2 = list(c(0, 0, 1), c(0, 0, -1), c(1, 0, 0), c(-1, 0, 0), c(0, 1, 0), c(0, -1, 0)))
hybrid_back <- list(sd3 = lapply(tet, function(d) -unit(d)))

# sd3 with a little p: 25 % s, 10 % 3p along the hybrid direction, 65 % d.
# Mixing p this way into all four hybrids keeps the set orthonormal
# (overlap 1/4 - (0.10 + 0.65)/3 = 0); p is odd, so it makes the bonding
# end larger (pure s + d hybrids are even: two equal ends). Shown as one
# extra picture after the sets.
sd3p_set <- list(n = 3, geometry = "tetrahedral, 25 % s, 10 % p, 65 % d",
                 hybrids = lapply(tet, function(d) {
                   cp <- sqrt(0.10 / 3); cd <- sqrt(0.65 / 3)
                   h(c(0, 0, 1 / 2), c(1, 1, cp * d[1]), c(1, -1, cp * d[2]), c(1, 0, cp * d[3]),
                     c(2, -1, cd * d[2] * d[3]), c(2, 1, cd * d[1] * d[3]),
                     c(2, -2, cd * d[1] * d[2]))
                 }))
hybrid_dirs$sd3p <- hybrid_dirs$sd3

# Coefficient matrix of a set (rows = hybrids, columns = (l, m)); must be
# orthonormal
coef_matrix <- function(set) {
  keys <- unique(unlist(lapply(set$hybrids, function(hh)
    vapply(hh, function(t) paste(t$l, t$m), ""))))
  t(vapply(set$hybrids, function(hh) {
    v <- setNames(numeric(length(keys)), keys)
    for (t in hh) v[paste(t$l, t$m)] <- v[paste(t$l, t$m)] + t$c
    v
  }, numeric(length(keys))))
}

# ---- viewer: one NGL viewer per page, pictures in a grid -----------------------
# NGLVieweR_gallery() draws every orbital in the same viewer and keeps a
# picture of each; clicking a picture loads that orbital into the viewer.
# (Separate viewers per panel would need one WebGL context each, up to 3 with
# NGL, and browsers allow only about 16 per page.)
#
# Each picture is an ordinary Ouroboros viewer of the nucleus (the atom
# itself is not drawn, a small sphere marks it), so it gets the default
# three-quarter view from its surfaces and a zoom that fits the drawn
# objects at 90 % of the frame, centred on them. The axes are a shape:
# shapes count for the zoom fit but not for the orientation.

nucleus <- molecule("H", 0, 0, 0)

# Grid points inside the drawn surface (Angstrom): its extent along x, y, z
surface_points <- function(cube, isolevel, sign) {
  v <- cube$data
  inside <- switch(sign, positive = v >= isolevel, negative = v <= -isolevel,
                   abs(v) >= isolevel)
  idx <- which(inside, arr.ind = TRUE) - 1
  sweep(idx %*% cube$axes, 2, cube$origin, "+") * BOHR
}

# Nucleus plus dashed, labelled x, y, z axes (Angstrom). Each axis spans the
# drawn surface along it, lo[k] to hi[k] (10 % beyond the surface, and at
# least a little past the nucleus on both sides), labelled at the + end, so
# the axes follow the object and do not shift the zoom fit.
add_axes <- function(w, pts) {
  R <- max(sqrt(rowSums(pts^2)))
  lo <- pmin(1.1 * apply(pts, 2, min), -0.2 * R)
  hi <- pmax(1.1 * apply(pts, 2, max), 0.2 * R)
  a <- max(abs(c(lo, hi)))
  dash <- function(k) {
    u <- c(0, 0, 0); u[k] <- 1
    n <- 29L; f <- seq(lo[k], hi[k] - 0.05 * a, length.out = n + 1); on <- seq(1, n, by = 2)
    data.frame(x1 = f[on] * u[1], y1 = f[on] * u[2], z1 = f[on] * u[3],
               x2 = f[on + 1] * u[1], y2 = f[on + 1] * u[2], z2 = f[on + 1] * u[3],
               color = "grey", radius = 0.006 * a)
  }
  addShape(w, cylinders = do.call(rbind, lapply(1:3, dash)),
           spheres = data.frame(x = 0, y = 0, z = 0, color = "black", radius = 0.025 * a),
           texts = data.frame(x = c(hi[1], 0, 0), y = c(0, hi[2], 0), z = c(0, 0, hi[3]),
                              text = c("x", "y", "z"), color = "#444444", size = 0.12 * a),
           name = "axes")
}

# A viewer of the nucleus with its axes; view: a preset or a basis of its own
nucleus_view <- function(pts, view = "three-quarter") {
  NGLVieweR_mole(nucleus, representation = NULL, view = view,
                 width = "720px", height = "540px") |>
    NGLVieweR::stageParameters(backgroundColor = "white") |>
    add_axes(pts)
}

# One picture: the viewer with its title and caption
item <- function(cube, title, caption, isolevel, sign = "both",
                 color = c("#2166ac", "#b2182b"), opacity = 0.85, name = "orbital") {
  w <- nucleus_view(surface_points(cube, isolevel, sign)) |>
    addCube(cube, isolevel, sign, color, opacity = opacity, name = name, digits = 3)
  list(view = w, title = title, caption = caption)
}

page <- function(title, intro, items, ncol, file) {
  g <- NGLVieweR_gallery(lapply(items, `[[`, "view"),
                         titles = vapply(items, `[[`, "", "title"),
                         captions = vapply(items, `[[`, "", "caption"), ncol = ncol,
                         hint = paste("Click a picture to view that orbital in the viewer",
                                      "above (drag to rotate, scroll to zoom)."))
  doc <- tagList(div(style = "font-family: sans-serif; max-width: 1200px; margin: auto;",
                     tags$h2(title), tags$p(HTML(intro)), g))
  path <- save_html_page(doc, file.path(tempdir(), file), title = title)
  cat(sprintf("%s: %d pictures, %.1f MB\n", path, length(items), file.size(path) / 1e6))
  if (interactive()) utils::browseURL(path)
}

# ---- atomic orbital galleries -------------------------------------------------

ao_item <- function(n, l, m, npts = 40) {
  L <- radius_containing(n, l)
  g <- make_grid(L, npts)
  v <- psi_on_grid(g, list(list(n = n, l = l, m = m, c = 1)))
  cube <- as_cube(v, g, gsub("<[^>]+>|&[a-z0-9#]+;", "", orbital_name(n, l, m)))
  c90 <- prob_isolevel(v)
  item(cube, orbital_name(n, l, m),
       sprintf("90%% surface |&psi;| = %.2g; box &plusmn;%.0f &Aring;", c90, L * BOHR),
       isolevel = c90, sign = if (l == 0 && n == 1) "positive" else "both")
}

intro <- paste(
  "Hydrogen-like orbitals &psi;<sub>nlm</sub> = R<sub>nl</sub>(r) Y<sub>lm</sub>(&theta;, &phi;)",
  "with real spherical harmonics (Z = 1), phase chosen so that the outermost part of R<sub>nl</sub>",
  "is positive. Blue: &psi; &gt; 0, red: &psi; &lt; 0. Each surface",
  "encloses 90% of the probability. Each picture is scaled to its orbital (see the box size);",
  "the dashed lines are the x, y and z axes. The pictures are drawn in the viewer when the",
  "page opens, which takes a few seconds.")

page("Hydrogen-like s, p and d orbitals",
     paste(intro, "Radial nodes: n &minus; l &minus; 1; the inner shells of 2s and 3s lie inside",
           "the outer surface (zoom in or rotate in the viewer to see them)."),
     c(lapply(1:3, function(n) ao_item(n, 0, 0)),
       lapply(c(1, -1, 0), function(m) ao_item(2, 1, m)),
       lapply(c(-2, -1, 1, 2, 0), function(m) ao_item(3, 2, m))),
     ncol = 4, "hydrogen_orbitals_spd.html")

page("Hydrogen-like f and g orbitals", paste(intro, "4f: the general set."),
     c(lapply(c(0, 1, -1, 2, -2, 3, -3), function(m) ao_item(4, 3, m, npts = 36)),
       lapply(-4:4, function(m) ao_item(5, 4, m, npts = 40))),
     ncol = 4, "hydrogen_orbitals_fg.html")

# ---- hybrid gallery -----------------------------------------------------------

# Colours of hybrids 1..6 in the all-hybrids pictures (ColorBrewer Dark2), and
# the single colour the button switches to
hybrid_palette <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02")
hybrid_green <- "#1B7837"

# Default view of an all-hybrids picture from its polyhedron: the main axis
# `up` points up on the screen (a bond for the tetrahedra, the axial bond for
# the bipyramid and octahedron, the plane normal for the planar sets), and the
# viewer looks from slightly above, at the azimuth and elevation (1 degree
# steps, elevation within `elev`) that maximise the smallest distance on the
# screen between the lobe tips and the nucleus: no lobe points at the viewer
# or hides another. Returns an Ouroboros view basis c(e1,0, e2,0, e3,0, 0,0,0,1).
polyhedron_basis <- function(dirs, up, elev = c(10, 35)) {
  u <- unit(up)
  a <- if (abs(u[1]) < 0.9) c(1, 0, 0) else c(0, 1, 0)
  a <- unit(a - sum(a * u) * u)
  bb <- c(u[2] * a[3] - u[3] * a[2], u[3] * a[1] - u[1] * a[3], u[1] * a[2] - u[2] * a[1])
  P <- rbind(do.call(rbind, lapply(dirs, unit)), c(0, 0, 0))
  best <- NULL; score <- -Inf
  for (el in seq(elev[1], elev[2], by = 1)) for (az in seq(0, 359, by = 1)) {
    v <- cospi(el / 180) * (cospi(az / 180) * a + sinpi(az / 180) * bb) + sinpi(el / 180) * u
    e2 <- unit(u - sum(u * v) * v)
    e1 <- c(e2[2] * v[3] - e2[3] * v[2], e2[3] * v[1] - e2[1] * v[3], e2[1] * v[2] - e2[2] * v[1])
    q <- P %*% cbind(e1, e2)
    sc <- min(stats::dist(q))
    if (sc > score + 1e-9) { score <- sc; best <- c(e1, 0, e2, 0, v, 0, 0, 0, 0, 1) }
  }
  best
}
# main axis and elevation range per set; sp: the line lies across the screen
hybrid_up <- list(sp = c(1, 0, 0), sp2 = c(0, 0, 1), sp3 = tet[[1]], sd3 = tet[[1]],
                  sd3p = tet[[1]], dsp2 = c(0, 0, 1), sp3d = c(0, 0, 1), sp3d2 = c(0, 0, 1))
hybrid_elev <- list(sp2 = c(20, 50), dsp2 = c(20, 50))
# The three tetrahedral sets (sp3, sd3, sd3 + p) share one view: one bond up,
# seen from 20 degrees above, the azimuth chosen with all 8 lobe directions
# of sd3 (so the tetrahedron and its opposite directions are all separated);
# with only the 4 bonds the search can line up the lower lobes and flatten
# the picture
tet_basis <- polyhedron_basis(c(lapply(tet, unit), lapply(tet, function(v) -unit(v))),
                              tet[[1]], elev = c(20, 20))

# psi of one hybrid along the ray t * d (t in Bohr)
psi_on_ray <- function(terms, d, t) {
  psi_on_grid(list(xyz = data.frame(x = t * d[1], y = t * d[2], z = t * d[3])), terms)
}

# Geometry frame: a stick from the nucleus to the tip of each lobe's surface
# (psi = isolevel, outermost point along its direction), a small sphere at
# the tip, and thin edges between directions at most 120 degrees apart
# (line, triangle, square, tetrahedron, trigonal bipyramid, octahedron).
# Lengths in Bohr in, Angstrom out.
add_frame <- function(w, tips, back = NULL, a) {
  P <- do.call(rbind, tips) * BOHR
  B <- if (length(back)) do.call(rbind, back) * BOHR
  allp <- rbind(P, B)
  sticks <- data.frame(x1 = 0, y1 = 0, z1 = 0, x2 = allp[, 1], y2 = allp[, 2], z2 = allp[, 3],
                       color = "#555555", radius = 0.012 * a)
  edges <- list()
  for (i in seq_len(nrow(P) - 1)) for (j in (i + 1):nrow(P)) {
    cosang <- sum(P[i, ] * P[j, ]) / sqrt(sum(P[i, ]^2) * sum(P[j, ]^2))
    if (cosang > cospi(120.5 / 180)) {
      edges[[length(edges) + 1]] <- data.frame(x1 = P[i, 1], y1 = P[i, 2], z1 = P[i, 3],
                                               x2 = P[j, 1], y2 = P[j, 2], z2 = P[j, 3],
                                               color = "#999999", radius = 0.006 * a)
    }
  }
  addShape(w, cylinders = do.call(rbind, c(list(sticks), edges)),
           spheres = data.frame(x = allp[, 1], y = allp[, 2], z = allp[, 3],
                                color = "#555555", radius = 0.03 * a),
           name = "geometry")
}

hybrid_items <- function(name, set, npts = 40) {
  C <- coef_matrix(set)
  stopifnot(max(abs(C %*% t(C) - diag(nrow(C)))) < 1e-12)   # orthonormal
  ls <- unique(unlist(lapply(set$hybrids, function(hh) vapply(hh, function(t) t$l, 0))))
  L <- max(vapply(ls, function(l) radius_containing(set$n, l), 0))
  g <- make_grid(L, npts)
  terms <- function(hh) lapply(hh, function(t) list(n = set$n, l = t$l, m = t$m, c = t$c))
  vals <- lapply(set$hybrids, function(hh) psi_on_grid(g, terms(hh)))
  c90 <- prob_isolevel(vals[[1]])
  one <- as_cube(vals[[1]], g, paste(name, "hybrid"))
  union <- as_cube(do.call(pmax, vals), g, paste(name, "set"))
  label <- gsub("([a-z])([0-9])", "\\1<sup>\\2</sup>", name)
  # tips of the lobes: outermost point along each direction with psi >= c90;
  # the large lobe must point along the given direction (checks the phase)
  t <- seq(0, L, length.out = 2000)
  tip <- function(hh, d) {
    v <- psi_on_ray(terms(hh), d, t)
    w <- psi_on_ray(terms(hh), -d, t)
    reach <- t[max(which(v >= c90))]
    # the positive lobe reaches further along d than the negative lobe along -d
    stopifnot(name == "sd3" || !any(w <= -c90) || reach > t[max(which(w <= -c90))])
    reach * d
  }
  dirs <- hybrid_dirs[[name]]
  tips <- Map(tip, set$hybrids, dirs)
  back <- if (!is.null(hybrid_back[[name]])) Map(tip, set$hybrids, hybrid_back[[name]])
  a <- 0.8 * union$n[1] * union$axes[1, 1] / 2 * BOHR
  # one colour per hybrid: the surface of max_k psi_k coloured by k, the
  # number of the largest hybrid (addMep() colours a surface by a second
  # cube on the same grid, as the potential colours an MEP surface). The
  # domain is fixed at 1..6, so hybrid k always gets hybrid_palette[k].
  idx <- as_cube(max.col(do.call(cbind, vals), ties.method = "first"), g, paste(name, "index"))
  basis <- if (name %in% c("sp3", "sd3", "sd3p")) tet_basis else
    polyhedron_basis(c(dirs, hybrid_back[[name]]), hybrid_up[[name]],
                     if (is.null(hybrid_elev[[name]])) c(10, 35) else hybrid_elev[[name]])
  all_view <- nucleus_view(surface_points(union, c90, "positive"), view = basis) |>
    addMep(density = union, potential = idx, isolevel = c90, domain = c(1, 6),
           colorScale = hybrid_palette, opacity = 0.5, name = "hybrid lobes",
           # only the nearest layer is drawn, so the colours of lobes behind
           # do not show through (depth pre-pass in the hook)
           param = list(frontOnly = TRUE)) |>
    add_frame(tips, back, a) |>
    addVisibilityToggle("hybrid lobes", names = "hybrid lobes") |>
    addColorScaleToggle(scales = list("one per hybrid" = hybrid_palette,
                                      "one colour" = rep(hybrid_green, 6)),
                        names = "hybrid lobes", label = "Colours")
  one <- item(one, sprintf("one %s hybrid", label),
              sprintf("n = %d; 90%% surface |&psi;| = %.2g", set$n, c90), isolevel = c90,
              name = "hybrid")
  one$view <- addSignToggle(one$view, names = "hybrid", colors = c("#2166ac", "#b2182b"),
                            titles = c("blue", "red"))
  list(one,
       list(view = all_view, title = sprintf("all %d %s hybrids", length(vals), label),
            caption = sprintf("%s; positive lobes at the same isovalue, with the geometry",
                              set$geometry)))
}

hyb_intro <- paste(
  "Hybrid orbitals as normalised combinations of hydrogen-like orbitals of one shell",
  "(n = 2 for sp<sup>x</sup>, n = 3 when d orbitals take part), e.g. sp<sup>3</sup>:",
  "&frac12;(s &plusmn; p<sub>x</sub> &plusmn; p<sub>y</sub> &plusmn; p<sub>z</sub>).",
  "Each set is orthonormal; the radial functions are positive outside, so the large lobe",
  "of each hybrid is positive and points along its direction.",
  "<br><b>One hybrid</b> (90 % probability surface): the overall sign of an orbital is",
  "arbitrary, since &psi; and &minus;&psi; describe the same electron, so the colours only tell",
  "the two signs apart. Blue is positive here; the button <i>Positive: blue</i> over the",
  "viewer switches to red positive.",
  "<br><b>All hybrids</b>: the positive lobes of the whole set (the surface of",
  "max<sub>k</sub> &psi;<sub>k</sub>), one colour per hybrid (button <i>Colours</i>: one",
  "colour), with the geometry: grey sticks along the hybrid directions to the tips of the",
  "lobes and thin edges of the polyhedron (line, triangle, square, tetrahedron, bipyramid,",
  "octahedron); <i>Hide hybrid lobes</i> leaves only the geometry.",
  "sd<sup>3</sup> uses d<sub>xy</sub>, d<sub>xz</sub>, d<sub>yz</sub>, which are even, so",
  "each hybrid also has a lobe in the opposite direction; below them, sd<sup>3</sup> + 10 %",
  "p, the practical form, has a larger bonding end.",
  "The pictures are drawn in the viewer when the page opens, which takes a few seconds.")
# sd3 + 10 % p: one hybrid and the whole set, placed directly below the pure
# sd3 pair (4 columns: row 2 holds sp3 and sd3, row 3 dsp2 and sd3 + p)
sd3p <- hybrid_items("sd3p", sd3p_set)
sd3p[[1]]$title <- "one sd<sup>3</sup> + 10 % p hybrid"
# A "more" link in a caption that opens a floating box with a longer
# explanation (inline handlers: the click must not reach the picture cell,
# which would load the picture into the viewer)
more_box <- function(text) {
  toggle <- paste0("event.preventDefault(); event.stopPropagation(); ",
                   "var b = this.parentNode.querySelector('.ouro-more-box'); ",
                   "b.style.display = b.style.display === 'block' ? 'none' : 'block';")
  close <- paste0("event.preventDefault(); event.stopPropagation(); ",
                  "this.parentNode.style.display = 'none';")
  paste0(
    '<span style="position: relative; display: inline-block;">',
    '<a href="#" onclick="', toggle, '">more</a>',
    '<span class="ouro-more-box" onclick="event.stopPropagation();" style="display: none; ',
    'position: absolute; z-index: 20; bottom: 1.5em; left: -160px; width: 340px; ',
    'padding: 8px 10px; background: #fffdf3; border: 1px solid #c9c2a0; border-radius: 4px; ',
    'box-shadow: 0 2px 8px rgba(0, 0, 0, 0.25); text-align: left; color: #222; ',
    'font-size: 112%; line-height: 1.35; cursor: auto;">', text,
    ' <a href="#" onclick="', close, '">close</a></span></span>')
}

sd3p_more <- paste(
  "s and d orbitals are even, &psi;(&minus;r) = &psi;(r), so every s + d hybrid has two",
  "equal ends: 41 % of &psi;<sup>2</sup> in each for pure sd<sup>3</sup>. A tetrahedron has",
  "no centre of inversion, so the back end does not point at a ligand but at the opposite",
  "face, between the other three; there its angular value toward those ligands is only",
  "&minus;0.04 (against +0.69 along its own direction), so it adds almost no overlap.",
  "In tetrahedral symmetry p and d<sub>xy</sub>, d<sub>xz</sub>, d<sub>yz</sub> belong to",
  "the same irreducible representation (t<sub>2</sub>), so the bonding orbitals of a real",
  "molecule mix in some p. Being odd, p shifts weight to the bonding end (64 % against",
  "20 % here), which gives more overlap and a stronger bond. For carbon p dominates",
  "(sp<sup>3</sup>); in transition-metal compounds the (n+1)p orbitals lie high, so the",
  "bonds are mostly s + d with a small p share. The 10 % used here is illustrative.")
sd3p[[1]]$caption <- paste(
  "25 % s, 10 % p, 65 % d. The odd p makes the bonding end larger (64 % against 20 %",
  "of &psi;<sup>2</sup>): what happens in practice.", more_box(sd3p_more))
sd3p[[2]]$title <- "all 4 sd<sup>3</sup> + 10 % p hybrids"
sets <- lapply(names(hybrid_sets), function(nm) hybrid_items(nm, hybrid_sets[[nm]]))
names(sets) <- names(hybrid_sets)
sets$sd3[[1]]$caption <- paste(
  "s and d are both even, so the hybrid is symmetric: two equal ends (41 % of",
  "&psi;<sup>2</sup> each), of which a tetrahedral ligand can use only one. In practice",
  "some p is mixed in (below).", sets$sd3[[1]]$caption)
order_items <- c(sets$sp, sets$sp2, sets$sp3, sets$sd3, sets$dsp2, sd3p, sets$sp3d, sets$sp3d2)
stopifnot(length(order_items) == 16)
page("Hybrid orbitals", hyb_intro, order_items, ncol = 4, "hybrid_orbitals.html")
