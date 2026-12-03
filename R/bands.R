# Band structures and densities of states of periodic calculations
# (PySCF k-point mean-field objects): k-point paths through the Brillouin
# zone, bands along them, the density of states, and their plots.

# Special points of the Brillouin zones, in fractional coordinates of the
# reciprocal vectors of the standard primitive cells (Setyawan and
# Curtarolo, Comput. Mater. Sci. 49, 299 (2010)); G is the zone centre.
.kpoints_special <- list(
  fcc = list(G = c(0, 0, 0), X = c(1/2, 0, 1/2), L = c(1/2, 1/2, 1/2), W = c(1/2, 1/4, 3/4),
             K = c(3/8, 3/8, 3/4), U = c(5/8, 1/4, 5/8)),
  bcc = list(G = c(0, 0, 0), H = c(1/2, -1/2, 1/2), N = c(0, 0, 1/2), P = c(1/4, 1/4, 1/4)),
  cubic = list(G = c(0, 0, 0), X = c(0, 1/2, 0), M = c(1/2, 1/2, 0), R = c(1/2, 1/2, 1/2)),
  hexagonal = list(G = c(0, 0, 0), M = c(1/2, 0, 0), K = c(1/3, 1/3, 0), A = c(0, 0, 1/2),
                   L = c(1/2, 0, 1/2), H = c(1/3, 1/3, 1/2)))

# Where the special points lie on the zone
.kpoints_description <- list(
  fcc = c(G = "zone centre",
          X = "centre of a square face (along a cube axis)",
          L = "centre of a hexagonal face (along a body diagonal)",
          W = "corner where two hexagons and a square meet",
          K = "middle of an edge between two hexagons",
          U = "middle of an edge between a hexagon and a square"),
  bcc = c(G = "zone centre",
          H = "corner where four faces meet (along a cube axis)",
          N = "centre of a face",
          P = "corner where three faces meet (along a body diagonal)"),
  cubic = c(G = "zone centre", X = "centre of a face", M = "middle of an edge",
            R = "corner"),
  hexagonal = c(G = "zone centre",
                M = "centre of a rectangular side face (in the basal plane)",
                K = "corner of the hexagon in the basal plane",
                A = "centre of the hexagonal top face",
                L = "middle of an edge of the top hexagon (above M)",
                H = "corner of the top hexagon (above K)"))

#' Special points of the Brillouin zone
#'
#' The special (high-symmetry) points of the Brillouin zone of a crystal's
#' lattice, as used by [kpath()]: their letters (Gamma for the zone
#' centre), where they lie on the zone, and their coordinates. The letters
#' follow the convention of Bouckaert, Smoluchowski and Wigner (1936); the
#' coordinates are those of Setyawan and Curtarolo (2010) for the standard
#' primitive cells.
#'
#' @param x A crystal (an `ouroboros_molecule` with a `cell` attribute) or a
#'   PySCF `Cell` of a recognised lattice (see [kpath()]).
#' @return A data frame: `point` (letter; Gamma as the Greek letter),
#'   `position` (where it lies on the zone), the fractional coordinates
#'   `f1`, `f2`, `f3` (in units of the reciprocal vectors of the cell), the
#'   Cartesian `kx`, `ky`, `kz` and the distance `k` from the zone centre
#'   (1/Angstrom, including 2 pi). Attribute `lattice`.
#' @seealso [kpath()], [brillouin_zone()], [NGLVieweR_brillouin_zone()].
#' @examples
#' f <- system.file("extdata", "cod", "9011998.cif", package = "Ouroboros")
#' special_kpoints(primitive_cell(read_cif(f, expand = "cell")))[c("point", "position", "k")]
#' @export
special_kpoints <- function(x) {
  m <- as_molecule(x)
  ce <- attr(m, "cell")
  if (is.null(ce)) stop("special_kpoints: no unit cell.", call. = FALSE)
  L <- ce$vectors * (ce$cells %||% c(1L, 1L, 1L))
  type <- .lattice_type(L)
  if (is.na(type)) {
    stop("special_kpoints: lattice not recognised (fcc and bcc primitive cells, cubic and ",
         "hexagonal cells are).", call. = FALSE)
  }
  sp <- .kpoints_special[[type]]
  B <- 2 * pi * t(solve(L))
  f <- do.call(rbind, sp)
  kc <- f %*% B
  out <- data.frame(point = .kpoint_label(names(sp)),
                    position = unname(.kpoints_description[[type]][names(sp)]),
                    f1 = f[, 1], f2 = f[, 2], f3 = f[, 3],
                    kx = kc[, 1], ky = kc[, 2], kz = kc[, 3], k = sqrt(rowSums(kc^2)))
  rownames(out) <- NULL
  attr(out, "lattice") <- type
  out
}

.kpath_default <- list(
  fcc = c("L", "G", "X", "W", "K", "G"),
  bcc = c("G", "H", "N", "G", "P", "H"),
  cubic = c("G", "X", "M", "G", "R", "X"),
  hexagonal = c("G", "M", "K", "G", "A", "L", "H", "A"))

# Lattice type from the cell vectors (rows, Angstrom)
.lattice_type <- function(L, tol = 1e-3) {
  len <- sqrt(rowSums(L^2))
  ang <- function(i, j) acos(sum(L[i, ] * L[j, ]) / (len[i] * len[j])) * 180 / pi
  a <- c(ang(2, 3), ang(1, 3), ang(1, 2))
  eq <- function(x, y) all(abs(x - y) < tol * max(1, abs(y)))
  equal <- eq(len, rep(len[1], 3))
  if (equal && eq(a, rep(60, 3))) return("fcc")
  if (equal && eq(a, rep(acos(-1/3) * 180 / pi, 3))) return("bcc")
  if (equal && eq(a, rep(90, 3))) return("cubic")
  if (eq(len[1], len[2]) && eq(a, c(90, 90, 120))) return("hexagonal")
  NA_character_
}

.kpoint_label <- function(x) ifelse(x == "G", "\u0393", x)

#' k-point paths through the Brillouin zone
#'
#' A path of k-points along lines between special points of the Brillouin
#' zone, for band structures ([band_structure()]). The lattice is found
#' from the cell vectors: face-centred cubic and body-centred cubic in
#' their primitive cells (as from [primitive_cell()]: all angles 60 or
#' 109.47 degrees), simple cubic, and hexagonal (gamma = 120 degrees). The
#' special points and default paths follow Setyawan and Curtarolo (2010):
#' fcc L-G-X-W-K-G, bcc G-H-N-G-P-H, cubic G-X-M-G-R-X, hexagonal
#' G-M-K-G-A-L-H-A, where G is the zone centre (Gamma).
#'
#' @param x A crystal (an `ouroboros_molecule` with a `cell` attribute) or a
#'   PySCF `Cell`.
#' @param path Special points in order, e.g. `c("L", "G", "X")`; `"|"`
#'   starts a new piece of the path (a jump). `NULL`: the default path of
#'   the lattice.
#' @param npoints Approximate number of k-points; they are spread over the
#'   segments in proportion to their lengths.
#' @param points Own special points: a named list of fractional coordinates
#'   (in units of the reciprocal vectors of the cell), for other lattices or
#'   other points; used together with `path`.
#' @return A data frame with one row per k-point: `distance` along the path
#'   (1/Angstrom, including the factor 2 pi), the fractional coordinates
#'   `f1`, `f2`, `f3`, the Cartesian `kx`, `ky`, `kz` (1/Angstrom), and
#'   `segment`. Attributes: `ticks` (label and distance of the special
#'   points; a jump gives a label such as "U|K"), `lattice`.
#' @seealso [band_structure()], [primitive_cell()].
#' @examples
#' f <- system.file("extdata", "cod", "9011998.cif", package = "Ouroboros")
#' si <- primitive_cell(read_cif(f, expand = "cell"))
#' p <- kpath(si, npoints = 60)
#' attr(p, "ticks")
#' @export
kpath <- function(x, path = NULL, npoints = 100, points = NULL) {
  m <- as_molecule(x)
  ce <- attr(m, "cell")
  if (is.null(ce)) stop("kpath: no unit cell.", call. = FALSE)
  L <- ce$vectors * (ce$cells %||% c(1L, 1L, 1L))
  type <- .lattice_type(L)
  special <- points %||% if (!is.na(type)) .kpoints_special[[type]]
  if (is.null(special)) {
    stop("kpath: lattice not recognised (fcc and bcc primitive cells, cubic and hexagonal ",
         "cells are); give `points` and `path`.", call. = FALSE)
  }
  path <- path %||% .kpath_default[[type]]
  if (is.null(path)) stop("kpath: give a path.", call. = FALSE)
  bad <- setdiff(path, c(names(special), "|"))
  if (length(bad)) stop("kpath: unknown point(s) ", paste(bad, collapse = ", "), ".", call. = FALSE)
  B <- 2 * pi * t(solve(L))                         # reciprocal vectors (rows), 1/Angstrom
  pieces <- split(path[path != "|"], cumsum(path == "|")[path != "|"])
  segs <- list()
  for (pc in pieces) {
    if (length(pc) < 2) next
    for (i in seq_len(length(pc) - 1)) {
      segs[[length(segs) + 1]] <- list(from = pc[i], to = pc[i + 1],
                                       first = i == 1, piece = length(segs) + 1)
    }
  }
  if (!length(segs)) stop("kpath: the path needs at least two points.", call. = FALSE)
  len <- vapply(segs, function(s) sqrt(sum(((special[[s$to]] - special[[s$from]]) %*% B)^2)), 0)
  n <- pmax(2L, round(npoints * len / sum(len)))
  rows <- list()
  ticks <- data.frame(label = character(), distance = numeric())
  d0 <- 0
  prev_end <- NULL
  for (i in seq_along(segs)) {
    s <- segs[[i]]
    t <- seq(0, 1, length.out = n[i] + 1)
    if (!is.null(prev_end) && identical(prev_end, s$from) && !s$first) t <- t[-1]
    f <- outer(1 - t, special[[s$from]]) + outer(t, special[[s$to]])
    d <- d0 + t * len[i]
    rows[[i]] <- data.frame(distance = d, f1 = f[, 1], f2 = f[, 2], f3 = f[, 3], segment = i)
    lab_from <- .kpoint_label(s$from)
    if (s$first && nrow(ticks) && abs(ticks$distance[nrow(ticks)] - d0) < 1e-12) {
      ticks$label[nrow(ticks)] <- paste0(ticks$label[nrow(ticks)], "|", lab_from)
    } else if (s$first || !nrow(ticks)) {
      ticks <- rbind(ticks, data.frame(label = lab_from, distance = d0))
    }
    ticks <- rbind(ticks, data.frame(label = .kpoint_label(s$to), distance = d0 + len[i]))
    d0 <- d0 + len[i]
    prev_end <- s$to
  }
  out <- do.call(rbind, rows)
  kc <- as.matrix(out[c("f1", "f2", "f3")]) %*% B
  out$kx <- kc[, 1]; out$ky <- kc[, 2]; out$kz <- kc[, 3]
  rownames(out) <- NULL
  attr(out, "ticks") <- ticks
  attr(out, "lattice") <- type
  out
}

# Orbital energies (Eh) of a k-point mean-field object: k-points x bands
.kpoint_energies <- function(e, nk) {
  e <- if (is.list(e)) do.call(rbind, lapply(e, as.numeric)) else as.matrix(e)
  if (nrow(e) != nk && ncol(e) == nk) e <- t(e)
  e
}

# Reference energy (Eh): the Fermi level of a smeared (metallic) calculation,
# found from its SCF orbital energies and smearing width (PySCF does not keep
# it), else the valence-band maximum over the given energies (k x bands)
.band_reference <- function(mf, e, nocc) {
  mu <- .fermi_level(mf)
  if (!is.null(mu)) return(list(value = mu, name = "Fermi level"))
  list(value = max(e[, nocc]), name = "valence-band maximum")
}

# Fermi level (Eh) of a restricted k-point calculation with smearing; NULL
# without smearing. Solves sum_k,n 2 f((e - mu) / sigma) / nk = electrons.
.fermi_level <- function(mf) {
  sigma <- tryCatch(mf$sigma, error = function(err) NULL)
  if (!is.numeric(sigma) || length(sigma) != 1 || is.na(sigma) || !(sigma > 0)) return(NULL)
  nk <- nrow(as.matrix(mf$kpts))
  es <- .kpoint_energies(mf$mo_energy, nk)
  method <- tryCatch(as.character(mf$smearing_method), error = function(err) "fermi")
  f <- if (method %in% c("gauss", "gaussian")) function(x) stats::pnorm(-x) else
    function(x) stats::plogis(-x)
  ne <- as.numeric(mf$cell$nelectron)
  count <- function(mu) sum(2 * f((es - mu) / sigma)) / nk - ne
  stats::uniroot(count, range(es) + c(-1, 1), tol = 1e-12)$root
}

#' Band structure of a periodic calculation
#'
#' Orbital energies along a k-point path ([kpath()]) from a converged PySCF
#' k-point mean-field calculation (e.g. `pbc.dft$KRKS`), computed
#' non-self-consistently with the density of the SCF (`mf$get_bands()`).
#' Energies are in eV relative to the valence-band maximum (insulators and
#' semiconductors; the highest occupied band over the path and the SCF
#' k-points) or to the Fermi level (calculations with smearing, e.g.
#' `pyscf_import("pbc.scf")$addons$smearing_(mf, sigma = 0.01)`; the Fermi
#' level is found from the SCF orbital energies, since PySCF does not keep
#' it).
#'
#' @param mf A converged PySCF k-point mean-field object (restricted).
#' @param path A k-point path from [kpath()]; default the standard path of
#'   the cell's lattice.
#' @param npoints Number of k-points of the default path.
#' @return A data frame with one row per k-point and band: `distance`
#'   (1/Angstrom), `k` (index), `band`, `energy` (eV, relative to the
#'   reference), `occupied` (for a metal: below the Fermi level). Attributes: `ticks`, `reference`
#'   ("valence-band maximum" or "Fermi level"), `reference_Eh`, `nocc`,
#'   and for an insulator `gap` (a list with the band gap, direct gap,
#'   their k-points along the path, in eV).
#' @seealso [kpath()], [density_of_states()], [plot_band_structure()].
#' @examples
#' \dontrun{
#' f <- system.file("extdata", "cod", "9011998.cif", package = "Ouroboros")
#' cell <- pyscf_cell(primitive_cell(read_cif(f, expand = "cell")), basis = "gth-dzvp",
#'                    pseudo = "gth-pbe", verbose = 0L)
#' mf <- RPySCF::pyscf_import("pbc.dft")$KRKS(cell, cell$make_kpts(c(4L, 4L, 4L)))
#' mf$xc <- "pbe"
#' mf$kernel()
#' bands <- band_structure(mf)
#' plot_band_structure(bands)
#' }
#' @export
band_structure <- function(mf, path = NULL, npoints = 100) {
  cell <- mf$cell
  path <- path %||% kpath(cell, npoints = npoints)
  kabs <- cell$get_abs_kpts(as.matrix(path[c("f1", "f2", "f3")]))
  res <- mf$get_bands(kabs)
  e <- .kpoint_energies(res[[1]], nrow(path))
  nocc <- as.integer(round(cell$nelectron)) %/% 2L
  e_scf <- .kpoint_energies(mf$mo_energy, nrow(as.matrix(mf$kpts)))
  ref <- .band_reference(mf, rbind(e, e_scf), nocc)
  ev <- .hartree_ev
  out <- data.frame(distance = rep(path$distance, ncol(e)), k = rep(seq_len(nrow(e)), ncol(e)),
                    band = rep(seq_len(ncol(e)), each = nrow(e)),
                    energy = as.vector((e - ref$value) * ev))
  out$occupied <- if (ref$name == "Fermi level") out$energy <= 0 else out$band <= nocc
  attr(out, "ticks") <- attr(path, "ticks")
  attr(out, "reference") <- ref$name
  attr(out, "reference_Eh") <- ref$value
  attr(out, "nocc") <- nocc
  if (ref$name == "valence-band maximum" && ncol(e) > nocc) {
    vb <- e[, nocc]; cb <- e[, nocc + 1]
    attr(out, "gap") <- list(gap = (min(cb) - max(vb)) * ev,
                             direct = min(cb - vb) * ev,
                             vbm_distance = path$distance[which.max(vb)],
                             cbm_distance = path$distance[which.min(cb)],
                             direct_distance = path$distance[which.min(cb - vb)])
  }
  out
}

#' Density of states of a periodic calculation
#'
#' The density of states (DOS) from the orbital energies of a k-point
#' calculation, broadened with Gaussians. With `kmesh`, the orbital energies
#' are computed non-self-consistently (`mf$get_bands()`) on a denser
#' Gamma-centred mesh than the SCF used, which gives a smoother DOS.
#'
#' @param mf A converged PySCF k-point mean-field object (restricted).
#' @param kmesh k-point mesh, e.g. `c(12, 12, 12)`; `NULL`: the SCF k-points.
#' @param sigma Gaussian width (standard deviation, eV). It should be at
#'   least the spacing of the band energies between neighbouring k-points;
#'   about 0.2 eV for silicon with a 12 x 12 x 12 mesh.
#' @param npoints Number of energy points.
#' @param range Energy range (eV, relative to the reference); default from
#'   the lowest band (less 3 `sigma`) to 10 eV above the reference. (The
#'   highest bands of a Gaussian basis are not meaningful.)
#' @param reference Reference energy in Eh (e.g. `attr(bands,
#'   "reference_Eh")` from [band_structure()], so that both use the same
#'   zero); `NULL`: the valence-band maximum or Fermi level of these energies.
#' @param vbm_band Optional band number whose maximum over the k-points is
#'   the zero (instead of `reference`), e.g. the top valence band of the
#'   undoped host in a doped supercell (band 32 for 16 silicon atoms), so
#'   that doped and undoped crystals share the zero.
#' @param project Optional rows (atoms of the cell, 1-based) to project the
#'   DOS onto: each state counts with its Mulliken weight on the basis
#'   functions of these atoms (the projected DOS, e.g. of a dopant).
#' @return A data frame: `energy` (eV), `dos` (states per eV per cell, both
#'   spins), `states` (integrated number of states up to the energy) and,
#'   with `project`, `projected` (states per eV on those atoms).
#'   Attributes: `reference`, `reference_Eh`, `nk`, `sigma`, `atoms` (atoms
#'   in the cell) and, for a smeared calculation, `fermi` (the Fermi level
#'   relative to the zero, eV).
#' @seealso [band_structure()], [plot_band_structure()], [plot_dos()].
#' @export
density_of_states <- function(mf, kmesh = NULL, sigma = 0.2, npoints = 1000, range = NULL,
                              reference = NULL, project = NULL, vbm_band = NULL) {
  cell <- mf$cell
  coef <- NULL
  if (is.null(kmesh)) {
    k <- mf$kpts
    nk <- nrow(as.matrix(k))
    e <- .kpoint_energies(mf$mo_energy, nk)
    if (!is.null(project)) coef <- mf$mo_coeff
  } else {
    k <- cell$make_kpts(as.integer(rep_len(kmesh, 3)))
    nk <- nrow(as.matrix(k))
    res <- mf$get_bands(k)
    e <- .kpoint_energies(res[[1]], nk)
    coef <- res[[2]]
  }
  wproj <- if (!is.null(project)) .mulliken_weights(cell, k, coef, project)
  nocc <- as.integer(round(cell$nelectron)) %/% 2L
  ref <- if (!is.null(vbm_band)) {
    list(value = max(e[, vbm_band]), name = "valence-band maximum")
  } else if (is.null(reference)) .band_reference(mf, e, nocc) else
    list(value = reference, name = "reference")
  ev <- .hartree_ev
  x <- as.vector((e - ref$value) * ev)
  range <- range %||% c(min(x) - 3 * sigma, 10)
  grid <- seq(range[1], range[2], length.out = npoints)
  w <- 2 / nk                                       # two electrons per orbital, per k-point
  dos <- vapply(grid, function(g) sum(stats::dnorm(g, x, sigma)) * w, 0)
  states <- vapply(grid, function(g) sum(stats::pnorm(g, x, sigma)) * w, 0)
  out <- data.frame(energy = grid, dos = dos, states = states)
  if (!is.null(wproj)) {
    wv <- as.vector(wproj)
    out$projected <- vapply(grid, function(g) sum(wv * stats::dnorm(g, x, sigma)) * w, 0)
  }
  attr(out, "reference") <- ref$name
  attr(out, "reference_Eh") <- ref$value
  attr(out, "nk") <- nk
  attr(out, "sigma") <- sigma
  attr(out, "atoms") <- as.integer(cell$natm)
  mu <- .fermi_level(mf)
  if (!is.null(mu)) attr(out, "fermi") <- (mu - ref$value) * ev
  out
}

# Mulliken weights of the orbitals (k-points x orbitals) on the basis
# functions of the given atoms (1-based rows): Re(sum_mu in A conj(C) (S C))
.mulliken_weights <- function(cell, kpts, coef, atoms) {
  # one row per atom: shell start, shell end, AO start, AO end (0-based, end
  # exclusive); reticulate gives a matrix (or a list of rows)
  sl <- cell$aoslice_by_atom()
  sl <- if (is.matrix(sl)) sl else do.call(rbind, lapply(sl, as.numeric))
  ao <- unlist(lapply(atoms, function(a) seq(sl[a, 3] + 1, sl[a, 4])))
  S <- cell$pbc_intor("int1e_ovlp", hermi = 1L, kpts = kpts)
  nk <- nrow(as.matrix(kpts))
  if (!is.list(S)) S <- lapply(seq_len(nk), function(i) S[i, , ])
  if (!is.list(coef)) coef <- lapply(seq_len(nk), function(i) coef[i, , ])
  t(vapply(seq_len(nk), function(i) {
    C <- as.matrix(coef[[i]])
    SC <- as.matrix(S[[i]]) %*% C
    colSums(Re(Conj(C[ao, , drop = FALSE]) * SC[ao, , drop = FALSE]))
  }, numeric(ncol(as.matrix(coef[[1]])))))
}

.hartree_ev <- 27.211386246

#' Plot a band structure (with the density of states)
#'
#' Bands from [band_structure()] along the k-point path, with the special
#' points marked; occupied and empty bands in two colours and the
#' reference energy (valence-band maximum or Fermi level) as a dashed line.
#' With `dos` (from [density_of_states()]), the density of states is drawn
#' at the right on the same energy axis.
#'
#' @param bands A data frame from [band_structure()].
#' @param dos Optional data frame from [density_of_states()].
#' @param range Energy range shown (eV); default from the lowest band to
#'   6 eV above the reference.
#' @param colors Colours of the occupied and empty bands.
#' @param compare Optional bands to compare with (another method, or a
#'   model such as free-electron bands): a data frame with `distance`,
#'   `energy` (eV, on the same zero) and `band`, drawn as grey dashed lines.
#' @param interactive Return an interactive 'plotly' version; default
#'   `getOption("Ouroboros.interactive", FALSE)`.
#' @return A ggplot object (or a plotly object with `interactive = TRUE`).
#' @seealso [band_structure()], [plot_dos()].
#' @export
plot_band_structure <- function(bands, dos = NULL, range = NULL,
                                colors = c(occupied = "#2166AC", empty = "#B2182B"),
                                compare = NULL,
                                interactive = getOption("Ouroboros.interactive", FALSE)) {
  .need_ggplot2()
  ticks <- attr(bands, "ticks")
  ref <- attr(bands, "reference") %||% "reference"
  ylab <- sprintf("E \u2212 E(%s) (eV)", if (ref == "Fermi level") "Fermi" else "VBM")
  range <- range %||% c(min(bands$energy), 6)
  b <- bands[bands$band %in% unique(bands$band[bands$energy >= range[1] &
                                                 bands$energy <= range[2]]), ]
  b$state <- ifelse(b$occupied, "occupied", "empty")   # metals: below the Fermi level
  b$text <- sprintf("band %d<br>E = %.3f eV", b$band, b$energy)
  xr <- base::range(b$distance)
  cmp <- NULL
  if (!is.null(compare)) {
    cmp <- compare[compare$energy >= range[1] - 5 & compare$energy <= range[2] + 5, ]
    cmp$text <- sprintf("compare: %.3f eV", cmp$energy)
  }
  bp <- ggplot2::ggplot(b, ggplot2::aes(.data$distance, .data$energy, group = .data$band,
                                        colour = .data$state, text = .data$text)) +
    ggplot2::geom_vline(xintercept = ticks$distance, colour = "grey70", linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
    # (the text aesthetic is for the plotly hover only)
    (if (!is.null(compare)) suppressWarnings(ggplot2::geom_line(
      data = cmp,
      ggplot2::aes(.data$distance, .data$energy, group = .data$band, text = .data$text),
      inherit.aes = FALSE, colour = "grey55", linetype = "dashed", linewidth = 0.45))) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::scale_colour_manual(values = colors, guide = "none") +
    ggplot2::scale_x_continuous(breaks = ticks$distance, labels = ticks$label,
                                expand = c(0, 0)) +
    ggplot2::coord_cartesian(xlim = xr, ylim = range) +
    ggplot2::labs(x = NULL, y = ylab, title = "Band structure") +
    ggplot2::theme_bw() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1)))
  if (is.null(dos)) {
    if (!isTRUE(interactive)) return(bp)
    w <- .interactive_plot(bp + ggplot2::labs(title = NULL), TRUE)
    return(plotly::layout(w, title = list(text = ""), margin = list(t = 50), annotations = list(
      list(text = "<b>Band structure</b>", x = 0, y = 1, xref = "paper", yref = "paper",
           xanchor = "left", yanchor = "bottom", showarrow = FALSE))))
  }
  d <- dos[dos$energy >= range[1] & dos$energy <= range[2], ]
  d$text <- sprintf("E = %.3f eV<br>DOS = %.3f /eV", d$energy, d$dos)
  dp <- ggplot2::ggplot(d, ggplot2::aes(.data$dos, .data$energy, text = .data$text, group = 1)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
    ggplot2::geom_path(colour = "grey20", linewidth = 0.5) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::coord_cartesian(ylim = range) +
    ggplot2::labs(x = "states/eV", y = NULL, title = "Density of states") +
    ggplot2::theme_bw() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1)))
  if (isTRUE(interactive)) {
    if (!requireNamespace("plotly", quietly = TRUE)) {
      stop("interactive = TRUE needs the 'plotly' package.", call. = FALSE)
    }
    # panel titles as annotations; the ggplot titles would become one plot
    # title in the top margin, drawn over the annotations
    bp <- bp + ggplot2::labs(title = NULL)
    dp <- dp + ggplot2::labs(title = NULL)
    w <- plotly::subplot(.interactive_plot(bp, TRUE), .interactive_plot(dp, TRUE), nrows = 1,
                         widths = c(0.74, 0.26), shareY = TRUE, titleX = TRUE, titleY = TRUE,
                         margin = 0.015)
    return(plotly::layout(w, title = list(text = ""), margin = list(t = 50), annotations = list(
      list(text = "<b>Band structure</b>", x = 0, y = 1, xref = "paper", yref = "paper",
           xanchor = "left", yanchor = "bottom", showarrow = FALSE),
      list(text = "<b>Density of states</b>", x = 0.755, y = 1, xref = "paper",
           yref = "paper", xanchor = "left", yanchor = "bottom", showarrow = FALSE))))
  }
  # static: the two panels side by side with a shared energy axis
  .side_by_side(bp, dp + ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                                        axis.ticks.y = ggplot2::element_blank()),
                widths = c(3, 1))
}

#' Plot a density of states
#'
#' One density of states from [density_of_states()], with the occupied part
#' filled, or several (a named list) as lines on one energy axis, e.g. a
#' crystal with and without dopants. A projected DOS (column `projected`)
#' is drawn as a filled area in the colour of its curve. A Fermi level
#' (attribute `fermi`) is marked by a dotted line.
#'
#' @param dos A data frame from [density_of_states()], or a named list of
#'   them.
#' @param range Energy range (eV); default all.
#' @param per_atom Divide by the number of atoms in the cell (to compare
#'   cells of different size).
#' @param fill Colour of the filled (occupied) part of a single DOS.
#' @param colors Colours of the curves of a list (recycled).
#' @param interactive Return an interactive 'plotly' version; default
#'   `getOption("Ouroboros.interactive", FALSE)`.
#' @return A ggplot object (or a plotly object with `interactive = TRUE`).
#' @seealso [density_of_states()], [plot_band_structure()].
#' @export
plot_dos <- function(dos, range = NULL, per_atom = FALSE, fill = "#9ECAE1",
                     colors = c("grey20", "#2166AC", "#B2182B", "#1B7837", "#E08214"),
                     interactive = getOption("Ouroboros.interactive", FALSE)) {
  .need_ggplot2()
  single <- is.data.frame(dos)
  lst <- if (single) list(DOS = dos) else dos
  if (is.null(names(lst))) names(lst) <- paste("DOS", seq_along(lst))
  cols <- stats::setNames(rep_len(colors, length(lst)), names(lst))
  unit <- if (per_atom) "states/eV/atom" else "states/eV"
  d <- do.call(rbind, lapply(names(lst), function(nm) {
    x <- lst[[nm]]
    if (!is.null(range)) x <- x[x$energy >= range[1] & x$energy <= range[2], ]
    k <- if (per_atom) attr(lst[[nm]], "atoms") %||% 1L else 1L
    data.frame(curve = nm, energy = x$energy, dos = x$dos / k,
               projected = if (!is.null(x$projected)) x$projected / k else NA_real_,
               text = sprintf("%s<br>E = %.3f eV<br>DOS = %.4f %s", nm, x$energy, x$dos / k, unit))
  }))
  d$curve <- factor(d$curve, levels = names(lst))
  ref <- attr(lst[[1]], "reference") %||% "reference"
  xlab <- sprintf("E \u2212 E(%s) (eV)", if (ref == "Fermi level") "Fermi" else "VBM")
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$energy, .data$dos, text = .data$text,
                                       group = .data$curve))
  if (single) {
    occ <- d[d$energy <= 0, ]
    p <- p + ggplot2::geom_area(data = occ, fill = fill, alpha = 0.7)
  }
  pr <- d[!is.na(d$projected), ]
  if (nrow(pr)) {
    pr$text <- sprintf("%s, projected<br>E = %.3f eV<br>%.4f %s", pr$curve, pr$energy,
                       pr$projected, unit)
    p <- p + ggplot2::geom_area(data = pr, ggplot2::aes(.data$energy, .data$projected,
                                                        fill = .data$curve),
                                alpha = 0.35, position = "identity")
  }
  p <- p + ggplot2::geom_line(ggplot2::aes(colour = .data$curve), linewidth = 0.5) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    ggplot2::scale_colour_manual(values = cols, name = NULL,
                                 guide = if (single) "none" else "legend") +
    ggplot2::scale_fill_manual(values = cols, guide = "none") +
    ggplot2::labs(x = xlab, y = unit, title = "Density of states") +
    ggplot2::theme_bw() +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1)))
  fermi <- do.call(rbind, lapply(names(lst), function(nm) {
    f <- attr(lst[[nm]], "fermi")
    if (is.null(f) || ref == "Fermi level") NULL else data.frame(curve = nm, x = f)
  }))
  if (!is.null(fermi) && nrow(fermi)) {
    fermi$curve <- factor(fermi$curve, levels = names(lst))
    p <- p + ggplot2::geom_vline(data = fermi, ggplot2::aes(xintercept = .data$x,
                                                            colour = .data$curve),
                                 linetype = "dotted", linewidth = 0.6)
  }
  .interactive_plot(p, interactive)
}

# Two ggplots side by side as one printable object, with the panels lined
# up (same row heights); drawn with grid, which ggplot2 uses
.side_by_side <- function(p1, p2, widths = c(1, 1)) {
  structure(list(plots = list(p1, p2), widths = widths), class = "ouroboros_plot_pair")
}

#' @export
print.ouroboros_plot_pair <- function(x, ...) {
  g <- lapply(x$plots, ggplot2::ggplotGrob)
  h <- grid::unit.pmax(g[[1]]$heights, g[[2]]$heights)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    1, 2, widths = grid::unit(x$widths, "null"))))
  for (i in 1:2) {
    g[[i]]$heights <- h
    grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = i))
    grid::grid.draw(g[[i]])
    grid::popViewport()
  }
  grid::popViewport()
  invisible(x)
}

#' The first Brillouin zone of a crystal
#'
#' The first Brillouin zone (the Wigner-Seitz cell of the reciprocal
#' lattice) of a crystal's cell: its vertices, edges and faces in reciprocal
#' space (1/Angstrom, including the factor 2 pi), from the planes that bisect
#' the reciprocal lattice vectors to the nearest neighbours.
#'
#' @param x A crystal (an `ouroboros_molecule` with a `cell` attribute) or a
#'   PySCF `Cell`.
#' @return A list: `vertices` (matrix, one row per vertex), `edges` (two
#'   columns of vertex rows), `faces` (list of vertex rows in order around
#'   each face), `reciprocal` (the reciprocal vectors, rows) and `lattice`.
#' @seealso [NGLVieweR_brillouin_zone()], [kpath()].
#' @examples
#' f <- system.file("extdata", "cod", "9011998.cif", package = "Ouroboros")
#' bz <- brillouin_zone(primitive_cell(read_cif(f, expand = "cell")))
#' c(vertices = nrow(bz$vertices), edges = nrow(bz$edges), faces = length(bz$faces))
#' @export
brillouin_zone <- function(x) {
  m <- as_molecule(x)
  ce <- attr(m, "cell")
  if (is.null(ce)) stop("brillouin_zone: no unit cell.", call. = FALSE)
  L <- ce$vectors * (ce$cells %||% c(1L, 1L, 1L))
  B <- 2 * pi * t(solve(L))
  n <- as.matrix(expand.grid(-2:2, -2:2, -2:2))
  n <- n[rowSums(abs(n)) > 0, , drop = FALSE]
  G <- n %*% B
  d <- rowSums(G^2) / 2
  # only planes that can bound the zone: their foot point G/2 lies inside
  # the half-spaces of all other planes
  foot <- G / 2
  keep <- vapply(seq_len(nrow(G)), function(i) all(G %*% foot[i, ] <= d + 1e-9), NA)
  G <- G[keep, , drop = FALSE]; d <- d[keep]
  np <- nrow(G)
  tri <- utils::combn(np, 3)
  vert <- list(); on <- list()
  tol <- 1e-8 * max(d)
  for (j in seq_len(ncol(tri))) {
    A <- G[tri[, j], , drop = FALSE]
    if (abs(det(A)) < 1e-10 * max(abs(A))^3) next
    v <- solve(A, d[tri[, j]])
    if (all(G %*% v <= d + tol)) {
      vert[[length(vert) + 1]] <- v
    }
  }
  V <- do.call(rbind, vert)
  # merge duplicates
  u <- V[1, , drop = FALSE]
  for (i in seq_len(nrow(V))[-1]) {
    if (min(sqrt(rowSums(sweep(u, 2, V[i, ])^2))) > 1e-6) u <- rbind(u, V[i, ])
  }
  V <- u
  onp <- abs(V %*% t(G) - matrix(d, nrow(V), np, byrow = TRUE)) < 1e-6 * max(d)  # vertex x plane
  faces <- list()
  for (p in seq_len(np)) {
    idx <- which(onp[, p])
    if (length(idx) < 3) next
    c0 <- colMeans(V[idx, , drop = FALSE])
    nrm <- G[p, ] / sqrt(sum(G[p, ]^2))
    e1 <- V[idx[1], ] - c0; e1 <- e1 / sqrt(sum(e1^2))
    e2 <- c(nrm[2] * e1[3] - nrm[3] * e1[2], nrm[3] * e1[1] - nrm[1] * e1[3],
            nrm[1] * e1[2] - nrm[2] * e1[1])
    ang <- atan2((V[idx, , drop = FALSE] - rep(c0, each = length(idx))) %*% e2,
                 (V[idx, , drop = FALSE] - rep(c0, each = length(idx))) %*% e1)
    faces[[length(faces) + 1]] <- idx[order(ang)]
  }
  edges <- unique(do.call(rbind, lapply(faces, function(f) {
    e <- cbind(f, c(f[-1], f[1]))
    t(apply(e, 1, sort))
  })))
  list(vertices = V, edges = edges, faces = faces, reciprocal = B,
       lattice = .lattice_type(L))
}

#' View the Brillouin zone with a k-point path
#'
#' Draws the first Brillouin zone of a crystal ([brillouin_zone()]) as a
#' wire frame in an NGL viewer, with the k-point path of a band structure
#' ([kpath()]), its special points (labelled, with G as the Greek Gamma) and
#' the reciprocal lattice vectors as arrows. Distances are in 1/Angstrom.
#'
#' @param x A crystal (an `ouroboros_molecule` with a `cell` attribute).
#' @param path A k-point path from [kpath()]; default the standard path of
#'   the lattice. `NULL` paths are recognised for fcc, bcc, simple cubic and
#'   hexagonal lattices; `FALSE` draws no path.
#' @param reciprocal Draw the reciprocal lattice vectors b1, b2, b3.
#' @param colors Colours of the zone edges, the path, the special points
#'   and the reciprocal vectors.
#' @param fill Fraction of the viewer filled by the zone.
#' @param width,height Widget size (CSS).
#' @return An NGLVieweR widget.
#' @seealso [brillouin_zone()], [kpath()], [plot_band_structure()].
#' @examples
#' \dontrun{
#' f <- system.file("extdata", "cod", "9011998.cif", package = "Ouroboros")
#' NGLVieweR_brillouin_zone(primitive_cell(read_cif(f, expand = "cell")))
#' }
#' @export
NGLVieweR_brillouin_zone <- function(x, path = NULL, reciprocal = TRUE,
                                     colors = c(edges = "#555555", path = "#B2182B",
                                                points = "#B2182B", reciprocal = "#2166AC"),
                                     fill = getOption("Ouroboros.fill", 0.9),
                                     width = NULL, height = NULL) {
  bz <- brillouin_zone(x)
  V <- bz$vertices
  R <- max(sqrt(rowSums(V^2)))
  if (is.null(path)) path <- kpath(x, npoints = 50)
  # an invisible anchor atom at Gamma carries the structure of the widget
  anchor <- molecule("H", 0, 0, 0, title = "Brillouin zone")
  w <- NGLVieweR::NGLVieweR(write_pdb(anchor), format = "pdb", width = width, height = height)
  w <- .with_hook(w)
  pts <- V
  if (isTRUE(reciprocal)) pts <- rbind(pts, bz$reciprocal * 1.15)
  w <- .view_setup(w, data.frame(symbol = "H", x = pts[, 1], y = pts[, 2], z = pts[, 3]),
                   TRUE, NULL, "three-quarter", "auto", fill, pad = 0.04 * R)
  w <- .finalise_view(w)
  ed <- data.frame(x1 = V[bz$edges[, 1], 1], y1 = V[bz$edges[, 1], 2], z1 = V[bz$edges[, 1], 3],
                   x2 = V[bz$edges[, 2], 1], y2 = V[bz$edges[, 2], 2], z2 = V[bz$edges[, 2], 3],
                   color = colors[["edges"]], radius = 0.006 * R)
  cyl <- list(ed)
  spheres <- data.frame(x = 0, y = 0, z = 0, color = colors[["points"]], radius = 0.025 * R)[0, ]
  texts <- data.frame(x = numeric(), y = numeric(), z = numeric(), text = character(),
                      color = character(), size = numeric())
  if (!isFALSE(path) && !is.null(path)) {
    segs <- split(path, path$segment)
    cyl[[2]] <- do.call(rbind, lapply(segs, function(sg) {
      a <- sg[1, ]; b <- sg[nrow(sg), ]
      data.frame(x1 = a$kx, y1 = a$ky, z1 = a$kz, x2 = b$kx, y2 = b$ky, z2 = b$kz,
                 color = colors[["path"]], radius = 0.012 * R)
    }))
    special <- .kpoints_special[[attr(path, "lattice") %||% bz$lattice]]
    used <- unique(unlist(strsplit(gsub("\u0393", "G", attr(path, "ticks")$label), "\\|")))
    if (!is.null(special)) {
      sp <- do.call(rbind, lapply(intersect(names(special), used), function(nm) {
        k <- as.numeric(special[[nm]] %*% bz$reciprocal)
        data.frame(x = k[1], y = k[2], z = k[3], label = .kpoint_label(nm))
      }))
      spheres <- data.frame(x = sp$x, y = sp$y, z = sp$z, color = colors[["points"]],
                            radius = 0.025 * R)
      off <- sp[c("x", "y", "z")]
      nr <- sqrt(rowSums(off^2))
      dir <- ifelse(nr > 1e-9, 1, 0)
      shift <- 0.08 * R
      texts <- data.frame(x = sp$x + dir * sp$x / pmax(nr, 1e-9) * shift,
                          y = sp$y + dir * sp$y / pmax(nr, 1e-9) * shift - (1 - dir) * shift,
                          z = sp$z + dir * sp$z / pmax(nr, 1e-9) * shift,
                          text = sp$label, color = "black", size = 0.09 * R)
    }
  }
  arrows <- NULL
  if (isTRUE(reciprocal)) {
    Bv <- bz$reciprocal
    arrows <- data.frame(x1 = 0, y1 = 0, z1 = 0, x2 = Bv[, 1], y2 = Bv[, 2], z2 = Bv[, 3],
                         color = colors[["reciprocal"]], radius = 0.01 * R)
    texts <- rbind(texts, data.frame(x = Bv[, 1] * 1.1, y = Bv[, 2] * 1.1, z = Bv[, 3] * 1.1,
                                     text = c("b1", "b2", "b3"), color = colors[["reciprocal"]],
                                     size = 0.08 * R))
  }
  addShape(w, cylinders = do.call(rbind, cyl), arrows = arrows,
           spheres = if (nrow(spheres)) spheres, texts = if (nrow(texts)) texts,
           name = "Brillouin zone")
}
