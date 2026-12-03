#' Bond lengths, angles and dihedral angles
#'
#' Internal coordinates of a molecule, of a PySCF result, or of every frame
#' of a trajectory (e.g. a [geomopt_trajectory()] result), for given atoms
#' (numbered from 1 in the order of the molecule).
#'
#' @param x An `ouroboros_molecule`, anything [as_molecule()] accepts (a
#'   PySCF `Mole` or mean-field object, ...), a list of molecules, or a
#'   [geomopt_trajectory()] result (its `frames` are used).
#' @param bonds,angles,dihedrals Lists of atom numbers: pairs for bond
#'   lengths, triples for angles (the middle atom is the vertex) and
#'   quadruples for dihedral angles; or matrices with one row per
#'   coordinate. Names of the list elements (or row names) name the
#'   results; default names are like `"r1-2"`, `"a1-2-3"` and `"d1-2-3-4"`.
#' @return For one molecule, a named numeric vector (Angstrom and degrees);
#'   for several, a data frame with a column `step` and one column per
#'   coordinate.
#' @examples
#' w <- molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
#'               c(0.1173, -0.4692, -0.4692))
#' internal_coordinates(w, bonds = list(r1 = c(1, 2), r2 = c(1, 3)),
#'                      angles = list(angle = c(2, 1, 3)))
#' @export
internal_coordinates <- function(x, bonds = NULL, angles = NULL, dihedrals = NULL) {
  frames <- if (is.list(x) && !is.null(x$frames)) x$frames
            else if (is.list(x) && !is.data.frame(x) && !inherits(x, "python.builtin.object")) x
            else list(x)
  spec <- function(v, k, prefix) {
    if (is.null(v)) return(list())
    l <- if (is.matrix(v)) {
      out <- lapply(seq_len(nrow(v)), function(i) v[i, ])
      names(out) <- rownames(v)
      out
    } else if (is.list(v)) v else list(v)
    for (s in l) if (length(s) != k)
      stop("internal_coordinates: ", prefix, " need ", k, " atoms each.", call. = FALSE)
    nm <- names(l) %||% rep("", length(l))
    nm[!nzchar(nm)] <- vapply(l[!nzchar(nm)], function(s)
      paste0(substr(prefix, 1, 1), paste(s, collapse = "-")), "")
    names(l) <- nm
    lapply(l, as.integer)
  }
  b <- spec(bonds, 2, "r"); a <- spec(angles, 3, "a"); dh <- spec(dihedrals, 4, "d")
  if (!length(c(b, a, dh))) stop("internal_coordinates: give bonds, angles or dihedrals.",
                                 call. = FALSE)
  one <- function(m) {
    if (!inherits(m, "ouroboros_molecule")) m <- as_molecule(m)
    X <- as.matrix(as.data.frame(m)[c("x", "y", "z")])
    n <- nrow(X)
    chk <- function(s) if (any(s < 1 | s > n))
      stop("internal_coordinates: atom numbers must be between 1 and ", n, ".", call. = FALSE)
    nrm <- function(v) sqrt(sum(v^2))
    ang <- function(u, v) acos(max(-1, min(1, sum(u * v) / (nrm(u) * nrm(v))))) * 180 / pi
    c(vapply(b, function(s) { chk(s); nrm(X[s[2], ] - X[s[1], ]) }, 0),
      vapply(a, function(s) { chk(s); ang(X[s[1], ] - X[s[2], ], X[s[3], ] - X[s[2], ]) }, 0),
      vapply(dh, function(s) {
        chk(s)
        b1 <- X[s[2], ] - X[s[1], ]; b2 <- X[s[3], ] - X[s[2], ]; b3 <- X[s[4], ] - X[s[3], ]
        cr <- function(u, v) c(u[2] * v[3] - u[3] * v[2], u[3] * v[1] - u[1] * v[3],
                               u[1] * v[2] - u[2] * v[1])
        n1 <- cr(b1, b2); n2 <- cr(b2, b3)
        m1 <- cr(n1, b2 / nrm(b2))
        atan2(sum(m1 * n2), sum(n1 * n2)) * 180 / pi
      }, 0))
  }
  vals <- lapply(frames, one)
  if (length(vals) == 1) return(vals[[1]])
  data.frame(step = seq_along(vals), do.call(rbind, vals), check.names = FALSE)
}
