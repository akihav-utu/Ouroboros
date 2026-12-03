# The Ouroboros render hook (inst/js/ouroboros-hook.js). Every Ouroboros
# viewer function registers it once per widget. It sets NGL's near clipping
# distance (clipDist = 0, unless stageParameters() sets clipDist) and runs
# the actions that need NGL JavaScript objects: per-atom colours, a surface
# coloured by a second volume, and trajectories.

.hook_js <- local({
  js <- NULL
  function() {
    if (is.null(js)) {
      f <- system.file("js", "ouroboros-hook.js", package = "Ouroboros")
      js <<- paste(readLines(f, warn = FALSE), collapse = "\n")
    }
    js
  }
})

.with_hook <- function(w) {
  if (!inherits(w, "NGLVieweR")) {
    stop("expected an NGLVieweR widget.", call. = FALSE)
  }
  if (!isTRUE(w$x$ouroboros$hook)) {
    w <- htmlwidgets::onRender(w, .hook_js())
    w$x$ouroboros$hook <- TRUE
    w$x$ouroboros$clipDist <- 0
    w$x$ouroboros$actions <- list()
  }
  w
}

.add_action <- function(w, action) {
  w <- .with_hook(w)
  action$id <- length(w$x$ouroboros$actions) + 1L
  w$x$ouroboros$actions <- c(w$x$ouroboros$actions, list(action))
  if (identical(action$type, "shape")) w <- .view_add_extra(w, action$name, .shape_points(action))
  # NGLVieweR fits the view to its own structures before the hook loads
  # volumes and trajectories; fit it again once they are loaded.
  if (action$type %in% c("volume", "mep")) w$x$ouroboros$view$autoView <- TRUE
  w
}

# View basis from the principal axes of the atom positions: a column-major
# 4 x 4 matrix with columns e1 (largest spread), e2, e3 = e1 x e2, for
# NGL's viewerControls.align(). The longest axis then lies horizontally and
# the shortest (the normal of a planar molecule) points at the viewer.
# Turn a view basis (column-major 4 x 4, columns = molecule axes shown along
# screen x, y, z) about the screen axes by `deg` = c(x, y, z) degrees
.rotate_basis <- function(b, deg) {
  deg <- rep_len(as.numeric(deg), 3) * pi / 180
  R1 <- function(a, i) {
    c0 <- cos(a); s0 <- sin(a)
    M <- diag(3)
    j <- setdiff(1:3, i)
    M[j, j] <- matrix(c(c0, s0, -s0, c0), 2)
    M
  }
  R <- R1(deg[3], 3) %*% R1(deg[2], 2) %*% R1(deg[1], 1)
  B <- matrix(b, 4)[1:3, 1:3] %*% t(R)
  c(B[, 1], 0, B[, 2], 0, B[, 3], 0, 0, 0, 0, 1)
}

.view_basis <- function(m) {
  xyz <- as.matrix(m[c("x", "y", "z")])
  if (nrow(xyz) < 2) return(NULL)
  X <- sweep(xyz, 2, colMeans(xyz))
  e <- eigen(crossprod(X), symmetric = TRUE)$vectors
  fix <- function(v) if (v[which.max(abs(v))] < 0) -v else v
  e1 <- fix(e[, 1])
  e2 <- fix(e[, 2])
  e3 <- c(e1[2] * e2[3] - e1[3] * e2[2], e1[3] * e2[1] - e1[1] * e2[3],
          e1[1] * e2[2] - e1[2] * e2[1])
  c(e1, 0, e2, 0, e3, 0, 0, 0, 0, 1)
}

# Largest |value| on the faces of a cube grid
.edge_max <- function(cube) {
  d <- cube$data
  n <- dim(d)
  max(abs(c(d[1, , ], d[n[1], , ], d[, 1, ], d[, n[2], ], d[, , 1], d[, , n[3]])))
}

.check_edge <- function(cube, isolevel) {
  if (inherits(cube, "ouroboros_cube") && length(dim(cube$data)) == 3 &&
      .edge_max(cube) >= abs(isolevel)) {
    warning("the isosurface at ", abs(isolevel), " reaches the edge of the ",
            "grid and is cut off there; increase 'margin'.", call. = FALSE)
  }
  invisible(cube)
}

.n_structures <- function(w) length(w$x$structures)

.check_structure <- function(w, structure, volume = FALSE) {
  n <- .n_structures(w)
  if (length(structure) != 1 || is.na(structure) || structure < 1 || structure > n) {
    stop("'structure' must be a number from 1 to ", n, ".", call. = FALSE)
  }
  ext <- w$x$structures[[structure]]$file_ext
  if (!volume && identical(ext, "cube")) {
    stop("structure ", structure, " is a cube volume, not a molecule.",
         call. = FALSE)
  }
  as.integer(structure)
}

# Colours as NGL integers (0xRRGGBB)
.color_int <- function(col) {
  m <- grDevices::col2rgb(col)
  as.integer(m[1, ] * 65536 + m[2, ] * 256 + m[3, ])
}
