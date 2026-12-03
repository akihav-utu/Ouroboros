#' Hydrogen bonds of a molecule
#'
#' Finds hydrogen bonds D-H...A from the geometry: a hydrogen covalently
#' bonded to a donor atom D, and an acceptor atom A that is not bonded to D,
#' with the H...A distance at most `max_distance` and the D-H...A angle at
#' least `min_angle`. The default limits (2.5 Angstrom, 120 degrees) are
#' common geometric criteria; for weak C-H...O contacts add `"C"` to
#' `donors`.
#'
#' @param x A molecule (anything [as_molecule()] accepts); bonds are guessed
#'   when missing.
#' @param max_distance Largest H...A distance (Angstrom).
#' @param min_angle Smallest D-H...A angle (degrees).
#' @param donors,acceptors Elements of donor and acceptor atoms.
#' @param between Optional: only hydrogen bonds between groups of atoms, e.g.
#'   two molecules of a complex. A list of atom-index vectors (see
#'   [molecule_fragments()]); donor and acceptor must be in different groups.
#' @return A data frame with one row per hydrogen bond: atom numbers
#'   `donor`, `hydrogen`, `acceptor` (1-based), `label` (from the atom
#'   labels), the distances `d_DA` and `d_HA` (Angstrom) and `angle`
#'   (degrees), sorted by `d_HA`.
#' @examples
#' # water dimer
#' w2 <- molecule(c("O", "H", "H", "O", "H", "H"),
#'                c(-1.551, -1.934, -0.600, 1.351, 1.680, 1.680),
#'                c(-0.115, 0.763, 0.040, 0.112, -0.355, -0.355),
#'                c(0, 0, 0, 0, -0.759, 0.759))
#' hydrogen_bonds(w2)
#' @export
hydrogen_bonds <- function(x, max_distance = 2.5, min_angle = 120,
                           donors = c("N", "O", "F"), acceptors = c("N", "O", "F"),
                           between = NULL) {
  m <- as_molecule(x)
  b <- .bonds_or_guess(m)
  xyz <- as.matrix(m[c("x", "y", "z")])
  real <- !m$ghost
  group <- rep(0L, nrow(m))
  if (!is.null(between)) {
    for (k in seq_along(between)) group[between[[k]]] <- k
  }
  nb <- .neighbours(nrow(m), b)
  out <- list()
  for (h in which(m$symbol == "H" & real)) {
    d <- nb[[h]]
    d <- d[m$symbol[d] %in% donors]
    if (length(d) != 1) next
    for (a in which(m$symbol %in% acceptors & real)) {
      if (a == d || a %in% nb[[d]]) next
      if (!is.null(between) && (group[a] == 0L || group[a] == group[d])) next
      dha <- sqrt(sum((xyz[a, ] - xyz[h, ])^2))
      if (dha > max_distance) next
      u <- xyz[d, ] - xyz[h, ]; v <- xyz[a, ] - xyz[h, ]
      ang <- acos(max(-1, min(1, sum(u * v) / sqrt(sum(u^2) * sum(v^2))))) * 180 / pi
      if (ang < min_angle) next
      out[[length(out) + 1]] <- data.frame(
        donor = d, hydrogen = h, acceptor = a,
        label = paste0(m$label[d], "-", m$label[h], "...", m$label[a]),
        d_DA = sqrt(sum((xyz[a, ] - xyz[d, ])^2)), d_HA = dha, angle = ang)
    }
  }
  if (!length(out)) {
    return(data.frame(donor = integer(), hydrogen = integer(), acceptor = integer(),
                      label = character(), d_DA = numeric(), d_HA = numeric(),
                      angle = numeric()))
  }
  res <- do.call(rbind, out)
  res <- res[order(res$d_HA), ]
  rownames(res) <- NULL
  res
}

#' Add hydrogen bonds as dashed lines
#'
#' Draws each hydrogen bond H...A as a thin line of alternating dashes
#' (default black on white, which stays visible on light and dark surfaces),
#' with the H...A distance as a label. The shapes are made with
#' [addShape()].
#'
#' @param NGLVieweR An NGLVieweR widget.
#' @param x The molecule shown in the widget (same coordinates).
#' @param hbonds Hydrogen bonds from [hydrogen_bonds()]; computed from `x`
#'   with the default criteria (and `...`) when `NULL`.
#' @param ... Passed to [hydrogen_bonds()].
#' @param radius Radius of the line (Angstrom).
#' @param dash Length of one dash (Angstrom).
#' @param color Colours of the dashes and of the gaps between them.
#' @param labels Label each bond with its H...A distance.
#' @param digits Decimals of the distance labels.
#' @param label_color,label_size Colour and size (Angstrom) of the labels.
#' @param name Name of the component.
#' @return The widget. The hydrogen bonds drawn are in
#'   `attr(widget, "hydrogen_bonds")`.
#' @export
addHydrogenBonds <- function(NGLVieweR, x, hbonds = NULL, ..., radius = 0.035,
                             dash = 0.2, color = c("black", "white"), labels = TRUE,
                             digits = 2, label_color = "black", label_size = 0.45,
                             name = "hydrogen bonds") {
  m <- as_molecule(x)
  if (is.null(hbonds)) hbonds <- hydrogen_bonds(m, ...)
  s <- .hbond_shape(m, hbonds, radius, dash, color, labels, digits, label_color,
                    label_size, name)
  w <- .add_action(NGLVieweR, c(list(type = "shape"), s))
  attr(w, "hydrogen_bonds") <- hbonds
  w
}

# Dashed H...A lines (and distance labels) as a shape list
.hbond_shape <- function(m, hbonds, radius = 0.035, dash = 0.2,
                         color = c("black", "white"), labels = TRUE, digits = 2,
                         label_color = "black", label_size = 0.45,
                         name = "hydrogen bonds") {
  color <- rep_len(color, 2)
  xyz <- as.matrix(m[c("x", "y", "z")])
  normal <- .plane_normal(xyz)
  cyl <- list(); txt <- list()
  for (k in seq_len(nrow(hbonds))) {
    p <- xyz[hbonds$hydrogen[k], ]; q <- xyz[hbonds$acceptor[k], ]
    len <- sqrt(sum((q - p)^2))
    n <- max(1L, as.integer(round(len / dash)))
    if (n %% 2 == 0) n <- n + 1L
    f <- seq(0, 1, length.out = n + 1)
    on <- seq(1, n, by = 2)
    seg <- data.frame(x1 = p[1] + f[on] * (q[1] - p[1]), y1 = p[2] + f[on] * (q[2] - p[2]),
                      z1 = p[3] + f[on] * (q[3] - p[3]),
                      x2 = p[1] + f[on + 1] * (q[1] - p[1]),
                      y2 = p[2] + f[on + 1] * (q[2] - p[2]),
                      z2 = p[3] + f[on + 1] * (q[3] - p[3]),
                      color = color[1], radius = radius * 1.1)
    cyl[[length(cyl) + 1]] <- rbind(
      data.frame(x1 = p[1], y1 = p[2], z1 = p[3], x2 = q[1], y2 = q[2], z2 = q[3],
                 color = color[2], radius = radius), seg)
    if (labels) {
      u <- (q - p) / len
      side <- c(normal[2] * u[3] - normal[3] * u[2], normal[3] * u[1] - normal[1] * u[3],
                normal[1] * u[2] - normal[2] * u[1])
      mid <- (p + q) / 2 + 0.3 * side
      txt[[length(txt) + 1]] <- data.frame(
        x = mid[1], y = mid[2], z = mid[3],
        text = formatC(hbonds$d_HA[k], format = "f", digits = digits),
        color = label_color, size = label_size)
    }
  }
  .shape(cylinders = if (length(cyl)) do.call(rbind, cyl),
         texts = if (length(txt)) do.call(rbind, txt), name = name)
}

# Unit normal of the best plane through points (smallest principal axis)
.plane_normal <- function(xyz) {
  if (nrow(xyz) < 3) return(c(0, 0, 1))
  X <- sweep(xyz, 2, colMeans(xyz))
  v <- svd(X)$v[, 3]
  v / sqrt(sum(v^2))
}

# Neighbour lists from a bond table
.neighbours <- function(n, bonds) {
  nb <- vector("list", n)
  for (i in seq_len(n)) nb[[i]] <- integer()
  for (k in seq_len(nrow(bonds))) {
    nb[[bonds$from[k]]] <- c(nb[[bonds$from[k]]], bonds$to[k])
    nb[[bonds$to[k]]] <- c(nb[[bonds$to[k]]], bonds$from[k])
  }
  nb
}

#' Fragments of a molecule
#'
#' Splits a molecule into its covalently bonded fragments (connected
#' components of the bond graph), e.g. the two bases of a base pair or the
#' molecules of a cluster.
#'
#' @param x A molecule; bonds are guessed when missing.
#' @return A list of atom-index vectors (1-based), ordered by their first
#'   atom.
#' @export
molecule_fragments <- function(x) {
  m <- as_molecule(x)
  nb <- .neighbours(nrow(m), .bonds_or_guess(m))
  comp <- rep(0L, nrow(m))
  k <- 0L
  for (i in seq_len(nrow(m))) {
    if (comp[i]) next
    k <- k + 1L
    queue <- i
    comp[i] <- k
    while (length(queue)) {
      j <- queue[1]; queue <- queue[-1]
      new <- nb[[j]][comp[nb[[j]]] == 0L]
      comp[new] <- k
      queue <- c(queue, new)
    }
  }
  unname(split(seq_len(nrow(m)), comp))
}

# A subset of the atoms of a molecule, with the bonds among them
.sub_molecule <- function(m, idx, title = attr(m, "title")) {
  b <- .bonds_or_guess(m)
  keep <- b$from %in% idx & b$to %in% idx
  bonds <- data.frame(from = match(b$from[keep], idx), to = match(b$to[keep], idx),
                      order = b$order[keep])
  molecule(m$symbol[idx], m$x[idx], m$y[idx], m$z[idx], label = m$label[idx],
           formal_charge = m$formal_charge[idx], ghost = m$ghost[idx], bonds = bonds,
           title = title)
}
