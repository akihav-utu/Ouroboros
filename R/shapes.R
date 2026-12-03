#' Add shapes: cylinders, arrows, spheres and text
#'
#' Draws geometric primitives with NGL's `Shape` class (`addCylinder()`,
#' `addArrow()`, `addSphere()`, `addText()`), for example measurements,
#' vectors or markers. The shapes are added by the Ouroboros render hook as
#' one component with a `"buffer"` representation.
#'
#' @param NGLVieweR An NGLVieweR widget.
#' @param cylinders,arrows,cones Data frames with the end points `x1`, `y1`,
#'   `z1`, `x2`, `y2`, `z2` (Angstrom), and optionally `color` and `radius`.
#'   Arrows and cones point from end 1 to end 2 (a cone's base is at end 1;
#'   NGL's arrows have a head of 1.5 times the shaft radius, so for larger
#'   heads draw a cylinder and a cone, as [addFieldArrows()] does).
#' @param spheres Data frame with `x`, `y`, `z`, and optionally `color` and
#'   `radius`.
#' @param texts Data frame with `x`, `y`, `z`, `text`, and optionally `color`
#'   and `size` (Angstrom).
#' @param name Name of the component.
#' @param param Parameters of the `"buffer"` representation (e.g. `opacity`).
#' @return The widget.
#' @examples
#' w <- NGLVieweR_mole(molecule(c("O", "H", "H"), c(0, 0.76, -0.76), c(0, 0.59, 0.59), 0))
#' w <- addShape(w, arrows = data.frame(x1 = 0, y1 = 0, z1 = 0, x2 = 0, y2 = 1.5, z2 = 0,
#'                                      color = "orange", radius = 0.05),
#'               texts = data.frame(x = 0, y = 1.8, z = 0, text = "dipole"))
#' @export
addShape <- function(NGLVieweR, cylinders = NULL, arrows = NULL, spheres = NULL,
                     texts = NULL, cones = NULL, name = "shape", param = list()) {
  .add_action(NGLVieweR, c(list(type = "shape"),
                           .shape(cylinders, arrows, spheres, texts, name, param, cones)))
}

# The shape as a list (an action without the type, or a gallery component
# with ext = "shape")
.shape <- function(cylinders = NULL, arrows = NULL, spheres = NULL, texts = NULL,
                   name = "shape", param = list(), cones = NULL) {
  seg <- function(d, radius) {
    if (is.null(d) || !nrow(d)) return(NULL)
    list(p1 = I(round(as.numeric(t(as.matrix(d[c("x1", "y1", "z1")]))), 3)),
         p2 = I(round(as.numeric(t(as.matrix(d[c("x2", "y2", "z2")]))), 3)),
         color = I(round(.rgb01(d$color %||% "grey", nrow(d)), 3)),
         radius = I(round(rep_len(as.numeric(d$radius %||% radius), nrow(d)), 4)))
  }
  # coordinates to 0.001 Angstrom keep the widget small
  pts <- function(d) I(round(as.numeric(t(as.matrix(d[c("x", "y", "z")]))), 3))
  s <- list(name = name, ext = "shape", param = param,
            cylinders = seg(cylinders, 0.05), arrows = seg(arrows, 0.05),
            cones = seg(cones, 0.1))
  if (!is.null(spheres) && nrow(spheres)) {
    s$spheres <- list(position = pts(spheres),
                      color = I(.rgb01(spheres$color %||% "grey", nrow(spheres))),
                      radius = I(rep_len(as.numeric(spheres$radius %||% 0.2), nrow(spheres))))
  }
  if (!is.null(texts) && nrow(texts)) {
    s$texts <- list(position = pts(texts),
                    color = I(.rgb01(texts$color %||% "black", nrow(texts))),
                    size = I(rep_len(as.numeric(texts$size %||% 0.5), nrow(texts))),
                    text = I(as.character(texts$text)))
  }
  s[!vapply(s, is.null, logical(1))]
}

# Colours as a flat r, g, b vector in 0-1
.rgb01 <- function(color, n) {
  as.numeric(grDevices::col2rgb(rep_len(color, n)) / 255)
}


#' Add a dipole-moment arrow
#'
#' Draws the electric dipole moment as an arrow (a cylinder with a cone head)
#' in the physics convention: it points from the negative towards the
#' positive end of the molecule. For a PySCF result the dipole moment is
#' taken from `mf$dip_moment(unit = "Debye")` and the arrow starts at the
#' centre of mass; a dipole vector can also be given directly with `origin`.
#'
#' @param NGLVieweR An NGLVieweR widget.
#' @param x A converged PySCF mean-field object, or a dipole vector
#'   `c(x, y, z)` in Debye.
#' @param origin Start of the arrow (Angstrom). Default: the centre of mass
#'   of `x$mol`; required when `x` is a vector.
#' @param scale Arrow length per Debye (Angstrom).
#' @param color Arrow colour.
#' @param radius,head_radius,head_length Shaft radius, head radius and head
#'   length (Angstrom).
#' @param label Label the arrow tip with the magnitude (`TRUE`), a text of
#'   your own, or `FALSE` for none.
#' @param name Name of the shape component.
#' @return The widget; `attr(widget, "dipole")` is the dipole vector (Debye).
#' @seealso [addShape()], [atomic_charges()].
#' @examples
#' w <- NGLVieweR_mole(molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
#'                              c(0.1173, -0.4692, -0.4692)))
#' w <- addDipole(w, c(0, 0, -1.98), origin = c(0, 0, 0.065))
#' \dontrun{
#' library(RPySCF)
#' mol <- gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
#'              basis = "aug-cc-pVDZ", verbose = 0)
#' mf <- scf_RHF(mol)
#' mf$kernel()
#' NGLVieweR_mole(mf) |> addAtomValues(atomic_charges(mf)) |> addDipole(mf)
#' }
#' @export
addDipole <- function(NGLVieweR, x, origin = NULL, scale = 0.6, color = "#e66101",
                      radius = 0.05, head_radius = 0.14, head_length = 0.3,
                      label = TRUE, name = "dipole") {
  if (is.numeric(x)) {
    d <- as.numeric(x)
    if (length(d) != 3) stop("a dipole vector needs three components (Debye).", call. = FALSE)
    if (is.null(origin)) stop("give 'origin' with a dipole vector.", call. = FALSE)
  } else {
    d <- as.vector(x$dip_moment(unit = "Debye", verbose = 0L))
    if (is.null(origin)) {
      mol <- x$mol
      xyz <- mol$atom_coords(unit = "Angstrom")
      mass <- as.vector(mol$atom_mass_list())
      origin <- colSums(xyz * mass) / sum(mass)
    }
  }
  origin <- as.numeric(origin)
  tip <- origin + scale * d
  L <- sqrt(sum((tip - origin)^2))
  hl <- min(head_length, 0.6 * L)
  base <- tip - (tip - origin) * hl / max(L, 1e-12)
  seg <- function(a, b, r) data.frame(x1 = a[1], y1 = a[2], z1 = a[3],
                                      x2 = b[1], y2 = b[2], z2 = b[3],
                                      color = color, radius = r)
  txt <- if (isTRUE(label)) sprintf("%.2f D", sqrt(sum(d^2))) else if (is.character(label)) label
  texts <- if (!is.null(txt)) {
    off <- if (L > 0) (tip - origin) / L * 0.3 else c(0, 0, 0.3)
    data.frame(x = tip[1] + off[1], y = tip[2] + off[2], z = tip[3] + off[3],
               text = txt, color = "black", size = 0.6)
  }
  w <- .add_action(NGLVieweR, c(list(type = "shape"),
                                .shape(cylinders = seg(origin, base, radius), texts = texts,
                                       name = name, cones = seg(base, tip, head_radius))))
  attr(w, "dipole") <- d
  w
}
