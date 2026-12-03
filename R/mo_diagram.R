# Molecular orbital correlation diagrams: plot_mo_diagram() and its helpers.
# Internal helpers carry the prefix .mo_.

.mo_part <- function(x, s) if (is.list(x)) x[[s]] else if (length(dim(x)) == 3) x[s, , ] else x[s, ]

# ---- labels: plotmath (static) and HTML (interactive) ----------------------
# names set as strings: \u escapes used as argument names become "<U+03C3>"
# when the package is installed in a non-UTF-8 locale
.mo_greek_name <- stats::setNames(c("sigma", "pi", "delta", "alpha", "beta"),
                                  c("\u03C3", "\u03C0", "\u03B4", "\u03B1", "\u03B2"))
.mo_orbital_label <- function(x, html = FALSE) {        # "1b1" -> 1*b[1], "1σg" -> 1*sigma[g]
  m <- regmatches(x, regexec("^([0-9]*)(\u03C3|\u03C0|\u03B4|[a-z])(.*)$", x))
  vapply(seq_along(x), function(i) {
    if (!length(m[[i]]) || x[i] == "") return(if (html) x[i] else paste0("'", x[i], "'"))
    num <- m[[i]][2]; sym <- m[[i]][3]; sub <- m[[i]][4]
    if (html) return(paste0(num, sym, if (nzchar(sub)) paste0("<sub>", sub, "</sub>")))
    s <- if (sym %in% names(.mo_greek_name)) .mo_greek_name[[sym]] else sym
    paste0(if (nzchar(num)) paste0(num, "*"), s, if (nzchar(sub)) paste0("[", sub, "]"))
  }, "")
}
.mo_formula_label <- function(x, html = FALSE) {        # "H2O" -> H[2]*O, "O2 α" -> O[2]~alpha
  vapply(x, function(s) {
    parts <- strsplit(s, " ", fixed = TRUE)[[1]]
    f <- parts[1]; spin <- if (length(parts) > 1) parts[2] else NULL
    el <- regmatches(f, gregexpr("[A-Z][a-z]?[0-9]*", f))[[1]]
    if (html) {
      out <- paste0(gsub("([0-9]+)", "<sub>\\1</sub>", el), collapse = "")
      return(paste(c(out, spin), collapse = " "))
    }
    out <- paste(vapply(el, function(e) {
      sym <- sub("[0-9]+$", "", e); n <- sub("^[A-Za-z]+", "", e)
      if (nzchar(n)) paste0(sym, "[", n, "]") else sym }, ""), collapse = "*")
    if (!is.null(spin)) out <- paste0(out, "~", if (spin %in% names(.mo_greek_name)) .mo_greek_name[[spin]] else paste0("'", spin, "'"))
    out
  }, "", USE.NAMES = FALSE)
}

.mo_irrep_label <- function(irrep, linear = FALSE) {
  base <- sub("[xy]$", "", irrep)
  if (!linear) return(tolower(base))
  lin <- c(A1g = "\u03C3g", A1u = "\u03C3u", E1g = "\u03C0g", E1u = "\u03C0u", E2g = "\u03B4g", E2u = "\u03B4u",
           A1 = "\u03C3", E1 = "\u03C0", E2 = "\u03B4")
  ifelse(base %in% names(lin), lin[base], tolower(base))
}

# orbitals of a molecule: energy, occupation, symmetry label, component (x/y of degenerate irreps)
.mo_column <- function(mol, C, e, occ) {
  e <- as.vector(e); occ <- as.vector(occ)
  lab <- rep("", length(e)); comp <- rep("", length(e))
  if (isTRUE(as.logical(mol$symmetry))) {
    symm <- RPySCF::pyscf_import("symm")
    irr <- tryCatch(unlist(symm$label_orb_symm(mol, mol$irrep_name, mol$symm_orb, C)),
                    error = function(err) NULL)
    if (!is.null(irr)) {
      linear <- mol$topgroup %in% c("Dooh", "Coov")
      base <- .mo_irrep_label(irr, linear)
      grp <- cumsum(c(TRUE, diff(e) > 1e-5 | base[-1] != base[-length(base)]))
      num <- stats::ave(as.numeric(!duplicated(grp)), base, FUN = cumsum)
      lab <- paste0(num, base)
      if (linear) comp <- ifelse(grepl("[xy]$", irr), sub("^.*([xy])$", "\\1", irr), "")
    }
  }
  data.frame(orbital = seq_along(e), energy = e, occupation = occ, label = lab, comp = comp)
}

# Rotate each degenerate set of atomic orbitals so that every orbital is a pure
# px, py, pz (or d component): diagonalise a weighted projector onto each AO component
.mo_align_degenerate <- function(C, e, S, comp_ao, tol = 1e-5) {
  grp <- cumsum(c(TRUE, diff(e) > tol))
  kinds <- unique(comp_ao[nzchar(comp_ao)])
  for (g in unique(grp)) {
    i <- which(grp == g)
    if (length(i) < 2 || !length(kinds)) next
    A <- Reduce(`+`, lapply(seq_along(kinds), function(k) {
      P <- diag(as.numeric(comp_ao == kinds[k]))
      k * t(C[, i]) %*% S %*% P %*% S %*% C[, i]
    }))
    C[, i] <- C[, i] %*% eigen((A + t(A)) / 2, symmetric = TRUE)$vectors
  }
  C
}

# A free atom with spherically averaged occupations: UHF in the ground-state
# spin, the open subshell's electrons of each spin spread evenly over its 2l+1
# orbitals (alpha first, Hund's rule); levels are the occupation-weighted mean
# of the alpha and beta orbital energies. Main-group atoms (one open subshell).
.mo_spherical_atom <- function(fm) {
  el <- RPySCF::pyscf_import("data.elements"); scf <- RPySCF::pyscf_import("scf")
  z <- as.integer(fm$atom_charges()[1]); n <- fm$nao_nr()
  cfg <- unlist(el$CONFIGURATION[[z + 1]])
  open <- which(vapply(0:3, function(l) cfg[l + 1] %% (2 * (2 * l + 1)) != 0, TRUE)) - 1
  if (length(open) == 0) {
    f <- scf$RHF(fm); f$verbose <- 0L; invisible(f$kernel())
    return(list(e = as.vector(f$mo_energy), occ = as.vector(f$mo_occ), C = matrix(f$mo_coeff, n, n)))
  }
  if (length(open) > 1) stop("atoms with more than one open subshell are not supported.", call. = FALSE)
  g <- 2 * open + 1; r <- cfg[open + 1] %% (2 * g)
  a_open <- min(r, g); b_open <- r - a_open; closed <- (z - r) / 2
  fm$spin <- as.integer(a_open - b_open); fm$build()
  oa <- c(rep(1, closed), rep(a_open / g, g)); ob <- c(rep(1, closed), if (b_open > 0) rep(b_open / g, g))
  occ <- rbind(c(oa, rep(0, n - length(oa))), c(ob, rep(0, n - length(ob))))
  f <- scf$UHF(fm); f$verbose <- 0L
  f$get_occ <- function(mo_energy = NULL, mo_coeff = NULL) occ
  invisible(f$kernel())
  ea <- as.vector(.mo_part(f$mo_energy, 1)); eb <- as.vector(.mo_part(f$mo_energy, 2)); tot <- colSums(occ)
  list(e = ifelse(tot > 0, (occ[1, ] * ea + occ[2, ] * eb) / pmax(tot, 1e-12), (ea + eb) / 2),
       occ = tot, C = matrix(.mo_part(f$mo_coeff, 1), n, n))
}

.mo_fragment_orbitals <- function(mol, atoms, name, cache = new.env()) {
  gto <- RPySCF::pyscf_import("gto")
  xyz <- mol$atom_coords()
  spec <- paste(vapply(atoms, function(i) sprintf("%s %.10f %.10f %.10f",
                mol$atom_symbol(i - 1L), xyz[i, 1], xyz[i, 2], xyz[i, 3]), ""), collapse = "; ")
  nel <- sum(mol$atom_charges()[atoms])
  fm <- gto$M(atom = spec, unit = "Bohr", basis = mol$basis, cart = mol$cart,
              spin = as.integer(nel %% 2), verbose = 0L,
              symmetry = length(atoms) > 1 && isTRUE(as.logical(mol$symmetry)))
  if (length(atoms) == 1) {
    a <- .mo_spherical_atom(fm)
    ao <- unlist(fm$ao_labels())
    shell <- sub("^\\S+\\s+\\S+\\s+([0-9]+[a-z]).*$", "\\1", ao)
    comp_ao <- trimws(sub("^\\S+\\s+\\S+\\s+[0-9]+[a-z]", "", ao))
    C <- .mo_align_degenerate(a$C, a$e, fm$intor("int1e_ovlp"), comp_ao)
    dom <- apply(abs(C), 2, which.max)
    lchar <- sub("^[0-9]+", "", shell[dom])                  # s, p, d, f of each orbital
    lnum <- match(lchar, c("s", "p", "d", "f", "g")) - 1
    # principal number from the order within each l (1s, 2s, 2p, 3s, 3p, 3d, ...);
    # degenerate components count once
    grp <- cumsum(c(TRUE, diff(a$e) > 1e-5))
    first <- !duplicated(grp)
    rank <- stats::ave(as.numeric(first), lchar, FUN = cumsum)
    col <- data.frame(orbital = seq_along(a$e), energy = a$e, occupation = a$occ,
                      label = paste0(lnum + rank, lchar), comp = comp_ao[dom])
    val <- a$occ > 1e-8
  } else {
    scf <- RPySCF::pyscf_import("scf")
    f <- if (nel %% 2 == 0) scf$RHF(fm) else scf$ROHF(fm)
    f$verbose <- 0L; invisible(f$kernel())
    C <- matrix(f$mo_coeff, fm$nao_nr())
    col <- .mo_column(fm, C, f$mo_energy, f$mo_occ)
    val <- .mo_valence_flags(fm, C, f$mo_energy, f$mo_occ, cache)
  }
  sl <- mol$aoslice_by_atom()
  idx <- unlist(lapply(atoms, function(i) if (sl[i, 4] > sl[i, 3]) seq(sl[i, 3] + 1, sl[i, 4])))
  Cm <- matrix(0, mol$nao, ncol(C)); Cm[idx, ] <- C
  list(column = col, C = Cm, name = name, idx = idx, valence = as.vector(val))
}

# Fragment-orbital decomposition: every molecular orbital written exactly in the
# combined set of fragment orbitals (plus the plain AOs of atoms in no fragment);
# the Mulliken gross population of each fragment orbital is its share of the
# orbital, and the shares of one orbital add up to 1.
.mo_fragment_populations <- function(mol, C, frs, fragments) {
  S <- mol$intor("int1e_ovlp")
  rest <- setdiff(seq_len(mol$natm), unlist(fragments))
  sl <- mol$aoslice_by_atom()
  extra <- if (length(rest)) {
    idx <- unlist(lapply(rest, function(i) seq(sl[i, 3] + 1, sl[i, 4])))
    diag(mol$nao)[, idx, drop = FALSE]
  }
  Fm <- do.call(cbind, c(lapply(frs, function(f) f$C), list(extra)))
  SF <- t(Fm) %*% S %*% Fm
  cf <- solve(SF, t(Fm) %*% S %*% matrix(C, mol$nao))
  P <- cf * (SF %*% cf)
  n <- vapply(frs, function(f) ncol(f$C), 1L)
  lapply(seq_along(frs), function(k) P[sum(n[seq_len(k - 1)]) + seq_len(n[k]), , drop = FALSE])
}

.mo_formula <- function(mol) {
  sym <- vapply(seq_len(mol$natm), function(i) mol$atom_pure_symbol(i - 1L), "")
  tab <- table(sym)
  ord <- if ("C" %in% names(tab)) c("C", if ("H" %in% names(tab)) "H", sort(setdiff(names(tab), c("C", "H"))))
         else sort(names(tab))
  paste0(ord, ifelse(tab[ord] > 1, tab[ord], ""), collapse = "")
}

# Valence orbitals as in a textbook diagram: all occupied orbitals plus as many
# virtuals as a minimal valence basis has left over (one function per occupied
# atomic orbital). The virtuals chosen are those with the largest weight in the
# space spanned by the free atoms' occupied orbitals (same basis), so diffuse
# Rydberg-like virtuals are skipped even when they lie lower in energy.
.mo_valence_flags <- function(mol, C, e, occ, cache) {
  C <- matrix(C, mol$nao); occ <- as.vector(occ); e <- as.vector(e)
  S <- mol$intor("int1e_ovlp"); sl <- mol$aoslice_by_atom()
  gto <- RPySCF::pyscf_import("gto")
  blocks <- lapply(seq_len(mol$natm), function(i) {
    sym <- mol$atom_symbol(i - 1L)
    if (is.null(cache[[sym]])) {
      fm <- gto$M(atom = paste(sym, "0 0 0"), basis = mol$basis, cart = mol$cart,
                  spin = as.integer(mol$atom_charges()[i] %% 2), verbose = 0L)
      a <- .mo_spherical_atom(fm)
      cache[[sym]] <- a$C[, a$occ > 1e-8, drop = FALSE]
    }
    Ca <- cache[[sym]]
    B <- matrix(0, mol$nao, ncol(Ca)); B[seq(sl[i, 3] + 1, sl[i, 4]), ] <- Ca
    B
  })
  A <- do.call(cbind, blocks)
  atom_of <- rep(seq_len(mol$natm), vapply(blocks, ncol, 1L))
  X <- t(C) %*% S %*% A
  w <- rowSums((X %*% solve(t(A) %*% S %*% A)) * X)        # atomic-valence weight per orbital
  flag <- occ > 1e-8
  k <- ncol(A) - sum(flag)
  virt <- which(!flag)
  if (k > 0 && length(virt)) {
    pick <- virt[order(-w[virt])][seq_len(min(k, length(virt)))]
    # complete degenerate sets cut by the count
    pick <- union(pick, virt[vapply(virt, function(v) any(abs(e[v] - e[pick]) < 1e-5), TRUE)])
    flag[pick] <- TRUE
  }
  attr(flag, "weight") <- w
  attr(flag, "minimal") <- list(A = A, atom = atom_of)
  flag
}

# Overlap population between two atom sets, computed in the minimal basis of
# free-atom occupied orbitals: c = (A'SA)^-1 A'S C, q = 2 sum_{a in A, b in B} c_a c_b (A'SA)_ab.
# Equal to the plain Mulliken value in a minimal basis, and stable when the basis
# has diffuse functions (where plain Mulliken populations are erratic).
.mo_overlap_population <- function(mol, C, minimal, atoms_A, atoms_B) {
  S <- mol$intor("int1e_ovlp"); A <- minimal$A
  M <- t(A) %*% S %*% A
  cm <- solve(M, t(A) %*% S %*% matrix(C, mol$nao))
  a <- minimal$atom %in% atoms_A; b <- minimal$atom %in% atoms_B
  vapply(seq_len(ncol(cm)), function(i) 2 * sum(outer(cm[a, i], cm[b, i]) * M[a, b, drop = FALSE]), 0)
}

.mo_window <- function(col, core_cutoff, n_virtual, valence = NULL) {
  if (!is.null(valence)) {
    col$valence <- valence[col$orbital]
    return(col[col$energy >= core_cutoff & col$valence, , drop = FALSE])
  }
  virt <- which(col$occupation == 0)
  col <- col[col$energy >= core_cutoff &
             (col$occupation > 0 | col$orbital %in% virt[seq_len(min(n_virtual, length(virt)))]), , drop = FALSE]
  col
}

.mo_layout_levels <- function(col, centre, degenerate, dy, width = 0.5, gap = 0.08, tol = 1e-4) {
  col <- col[order(col$energy), , drop = FALSE]
  col$group <- cumsum(c(TRUE, diff(col$energy) > tol))
  col$k  <- stats::ave(col$energy, col$group, FUN = seq_along)
  col$nk <- stats::ave(col$energy, col$group, FUN = length)
  if (degenerate == "side") {
    tot <- col$nk * width + (col$nk - 1) * gap
    col$x0 <- centre - tot / 2 + (col$k - 1) * (width + gap)
    col$dy <- 0
  } else {                                         # "stack": small vertical offsets
    col$x0 <- centre - width / 2
    col$dy <- (col$k - 1) * dy
  }
  col$x1 <- col$x0 + width
  col
}

# electrons per orbital: Hund's rule within each degenerate set of a restricted column
.mo_electrons <- function(col, spin = c("both", "alpha", "beta")) {
  spin <- match.arg(spin)
  col$n_up <- 0; col$n_down <- 0
  for (g in unique(col$group)) {
    i <- which(col$group == g)
    if (spin != "both") {
      on <- col$occupation[i] > 0.5
      if (spin == "alpha") col$n_up[i] <- as.numeric(on) else col$n_down[i] <- as.numeric(on)
      next
    }
    N <- round(sum(col$occupation[i])); k <- length(i)
    col$n_up[i][seq_len(min(N, k))] <- 1
    col$n_down[i][seq_len(max(0, N - k))] <- 1
  }
  col
}

# half-headed arrows standing on the level line; in a stacked degenerate set
# all electrons of the set stand side by side on its top line
.mo_harpoons <- function(lev, L, bx, by, sep, degenerate) {
  out <- list()
  arrow <- function(x, y, up) if (up)
    data.frame(x = c(x, x), y = c(y, y + L), xend = c(x, x - bx), yend = c(y + L, y + L - by)) else
    data.frame(x = c(x, x), y = c(y + L, y), xend = c(x, x + bx), yend = c(y, y + by))
  tokens_of <- function(r) unlist(lapply(r, function(i) c(
    if (lev$n_up[i] > 0 && lev$n_down[i] > 0) "pair",
    if (lev$n_up[i] > 0 && lev$n_down[i] == 0) "up",
    if (lev$n_down[i] > 0 && lev$n_up[i] == 0) "down")))
  for (key in unique(lev$key)) {
    gs <- unique(lev$group[lev$key == key])
    sets <- lapply(gs, function(g) {
      r <- which(lev$key == key & lev$group == g)
      list(r = r, tok = tokens_of(r), y = max(lev$yp[r]), ylo = min(lev$yp[r]),
           x0 = min(lev$x0[r]), x1 = max(lev$x1[r]))
    })
    sets <- sets[vapply(sets, function(z) length(z$tok) > 0, TRUE)]
    if (!length(sets)) next
    sets <- sets[order(vapply(sets, function(z) z$ylo, 0))]
    # sets whose arrows would run into the next set form a cluster; their
    # electrons are laid out side by side, lowest level on the left
    cl <- cumsum(c(TRUE, vapply(seq_along(sets)[-1], function(i)
      sets[[i]]$ylo - sets[[i - 1]]$y > L * 1.05, TRUE)))
    for (c0 in unique(cl)) {
      mem <- sets[cl == c0]
      if (degenerate == "side" && length(mem) == 1 && length(mem[[1]]$r) > 1) {
        z <- mem[[1]]; own <- unlist(lapply(z$r, function(i) if (lev$n_up[i] > 0 || lev$n_down[i] > 0) i))
        xs <- (lev$x0[own] + lev$x1[own]) / 2; ys <- lev$yp[own]; tok <- z$tok
      } else {
        tok <- unlist(lapply(mem, function(z) z$tok))
        ys <- unlist(lapply(mem, function(z) rep(z$y, length(z$tok))))
        x0 <- min(vapply(mem, function(z) z$x0, 0)); x1 <- max(vapply(mem, function(z) z$x1, 0))
        xs <- if (length(tok) == 1) (x0 + x1) / 2 else seq(x0 + 0.08, x1 - 0.08, length.out = length(tok))
      }
      for (t in seq_along(tok)) {
        if (tok[t] == "pair") {
          out[[length(out) + 1]] <- arrow(xs[t] - sep / 2, ys[t], TRUE)
          out[[length(out) + 1]] <- arrow(xs[t] + sep / 2, ys[t], FALSE)
        } else out[[length(out) + 1]] <- arrow(xs[t], ys[t], tok[t] == "up")
      }
    }
  }
  if (length(out)) do.call(rbind, out) else NULL
}

# spread label positions so that neighbours are at least `gap` apart
.mo_spread <- function(y, gap) {
  o <- order(y); z <- y[o]
  for (it in 1:50) {
    d <- diff(z); bad <- which(d < gap)
    if (!length(bad)) break
    for (b in bad) { m <- (z[b] + z[b + 1]) / 2; z[b] <- m - gap / 2; z[b + 1] <- m + gap / 2 }
  }
  out <- y; out[o] <- z; out
}

.mo_component_colours <- c(x = "#d95f02", y = "#1b9e77", z = "#7570b3", xy = "#e7298a",
                        yz = "#66a61e", xz = "#e6ab02", "z^2" = "#a6761d", "x2-y2" = "#666666")

# Move levels of one column apart in the drawing so that a set (with its stack
# height) and the next set are at least `gap` apart; order is kept and each
# crowded cluster stays centred on its mean energy. Returns the shift per row.
.mo_separate_levels <- function(col, gap) {
  grp <- unique(col$group)
  y <- vapply(grp, function(g) min(col$y[col$group == g]), 0)
  h <- vapply(grp, function(g) max(col$dyp[col$group == g]), 0)        # stack height
  z <- y
  for (it in 1:200) {
    moved <- FALSE
    for (i in seq_along(z)[-1]) {
      need <- z[i - 1] + h[i - 1] + gap - z[i]
      if (need > 1e-12) { z[i - 1] <- z[i - 1] - need / 2; z[i] <- z[i] + need / 2; moved <- TRUE }
    }
    if (!moved) break
  }
  stats::setNames(z - y, grp)[as.character(col$group)]
}

# caption naming the sets drawn away from their energies
.mo_shift_caption <- function(lev, ulab, html) {
  mv <- lev[abs(lev$shift) > 1e-9 & !duplicated(lev[, c("key", "group")]), , drop = FALSE]
  if (!nrow(mv)) return(NULL)
  txt <- sprintf("%s %s %.3f", mv$column, ifelse(nzchar(mv$label), mv$label, paste("orbital", mv$orbital)), mv$y)
  if (length(txt) > 6) txt <- c(txt[1:6], "...")
  paste(strwrap(paste0("Levels moved apart for clarity (true energies, ", ulab, "): ",
                       paste(txt, collapse = "; ")), width = 100), collapse = "\n")
}

#' Molecular orbital correlation diagram
#'
#' Draws the classical molecular orbital (MO) diagram of a PySCF result with
#' 'ggplot2': the orbital levels of the molecule in the middle and, optionally,
#' the levels of one or two fragments (atoms or groups of atoms) at the sides,
#' joined by dashed correlation lines to the molecular orbitals they
#' contribute to. Electrons are drawn as half arrows on the levels (Hund's rule
#' within degenerate sets); degenerate orbitals are stacked closely and
#' coloured by component (px, py, pz; πx, πy).
#'
#' * **Fragment levels.** A fragment of one atom is computed as the free
#'   atom with spherically averaged occupations (UHF in its ground-state spin,
#'   the open subshell's electrons spread evenly over its 2l+1 orbitals, levels
#'   the occupation-weighted mean of the alpha and beta orbital energies), so
#'   that 2p stays degenerate. Atoms with more than one open subshell (e.g. Cr)
#'   are not supported. A fragment of several atoms is computed with RHF (ROHF
#'   for an odd number of electrons). All fragments use the molecule's basis
#'   and geometry.
#' * **Correlation lines.** Each molecular orbital is written exactly in the
#'   combined set of fragment orbitals; the Mulliken gross population of a
#'   fragment orbital is its share of the molecular orbital (the shares add up
#'   to 1). A line is drawn for every share of at least `threshold`, and a
#'   fragment level outside the displayed set is added when it has such a
#'   share. Line colour follows the component of a degenerate set; otherwise it
#'   is darker for larger shares.
#' * **Valence orbitals.** With `virtuals = "valence"` the diagram shows, as in
#'   textbooks, the occupied orbitals and as many virtual orbitals as a minimal
#'   basis of free-atom orbitals leaves over. They are chosen by their weight in
#'   the space of the free atoms' occupied orbitals, so diffuse, Rydberg-like
#'   virtuals are skipped even when they lie lower. `virtuals = "all"` shows the
#'   lowest `n_virtual` virtuals of every column instead.
#' * **Annotations.** `annotate = TRUE` marks the HOMO and LUMO and, with
#'   fragments, the character of each valence orbital at the right:
#'   bonding, nonbonding or antibonding from the overlap population between the
#'   two fragments (or a fragment and the rest of the molecule), computed in the
#'   minimal basis of free-atom orbitals and counted as if the orbital were
#'   doubly occupied; |q| < 0.1 is nonbonding.
#' * **Open shells.** Restricted open-shell results (ROHF, ROKS) are drawn like
#'   closed-shell ones, with single electrons where the occupation is 1 (the
#'   textbook O2 diagram). Unrestricted results (UHF, UKS) get an alpha and a
#'   beta column and take no fragments.
#'
#' Symmetry labels (e.g. 2a1, 1b2, 1σg) are shown when the molecule was built
#' with `symmetry = TRUE`; sigma and pi labels are used for linear molecules.
#' Labels of the middle column sit under the right end of their level; a label
#' crowded by a neighbouring level moves out to the right with a diagonal
#' leader.
#'
#' @param mf A converged PySCF mean-field object (RHF, ROHF, UHF, RKS, ...).
#' @param fragments `NULL`, or a list of one or two vectors of atom numbers
#'   (row numbers of the molecule), drawn on the left and the right. List
#'   names are the column titles, e.g. `list(O = 1, H2 = 2:3)`.
#' @param unit `"eV"` or `"Hartree"`.
#' @param virtuals `"valence"` (default) or `"all"`; see Details.
#' @param n_virtual With `virtuals = "all"`, the number of virtual orbitals
#'   shown per column.
#' @param core_cutoff Orbitals below this energy (Hartree) are left out (the
#'   core).
#' @param threshold Smallest share of a molecular orbital that gets a
#'   correlation line.
#' @param degenerate `"stack"` (degenerate orbitals drawn closely on top of
#'   each other) or `"side"` (side by side).
#' @param separate Move levels that are too close to draw apart, keeping their
#'   order. The true energies are then given in a caption and in the hover
#'   text. Default `FALSE`: every level at its exact energy.
#' @param labels Label the orbitals.
#' @param electrons Draw the electrons.
#' @param annotate Add HOMO/LUMO and bonding character at the right.
#' @param interactive Return an interactive 'plotly' version (via
#'   `plotly::ggplotly()`) with hover texts, instead of the ggplot. The default
#'   is `getOption("Ouroboros.interactive", FALSE)`, so a document can switch
#'   all plots with `options(Ouroboros.interactive = TRUE)`.
#' @return A ggplot object (or a plotly object with `interactive = TRUE`).
#'   The attribute `"levels"` holds the levels drawn: column, orbital number,
#'   label, component, energy (Hartree), occupation and overlap population.
#' @seealso [plot_mo_levels()] for a plain level diagram, [mo_table()].
#' @examples
#' \dontrun{
#' library(RPySCF)
#' mol <- gto_M(atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
#'              basis = "sto-3g", symmetry = TRUE, verbose = 0)
#' mf <- scf_RHF(mol)
#' mf$kernel()
#' plot_mo_diagram(mf, fragments = list(O = 1, H2 = 2:3), unit = "Hartree",
#'                 annotate = TRUE)
#'
#' # an interactive version for web pages
#' plot_mo_diagram(mf, fragments = list(O = 1, H2 = 2:3), interactive = TRUE)
#'
#' # triplet O2: ROHF gives the textbook diagram with the atoms at the sides
#' o2 <- gto_M(atom = "O 0 0 0; O 0 0 1.2075", basis = "6-31g", spin = 2,
#'             symmetry = TRUE, verbose = 0)
#' rohf <- pyscf_import("scf")$ROHF(o2)
#' rohf$kernel()
#' plot_mo_diagram(rohf, fragments = list(O = 1, O = 2), unit = "Hartree")
#' }
#' @export
plot_mo_diagram <- function(mf, fragments = NULL, unit = c("eV", "Hartree"),
                            virtuals = c("valence", "all"), n_virtual = 3,
                            core_cutoff = -5, threshold = 0.02,
                            degenerate = c("stack", "side"), separate = FALSE,
                            labels = TRUE, electrons = TRUE, annotate = FALSE,
                            interactive = getOption("Ouroboros.interactive", FALSE)) {
  .need_ggplot2()
  .need_rpyscf()
  unit <- match.arg(unit); degenerate <- match.arg(degenerate); virtuals <- match.arg(virtuals)
  vcache <- new.env()
  html <- isTRUE(interactive)
  f_e <- if (unit == "eV") .HARTREE2EV else 1
  ulab <- if (unit == "eV") "eV" else "Eh"
  mol <- mf$mol
  S <- mol$intor("int1e_ovlp")
  unrestricted <- is.list(mf$mo_energy) || (is.matrix(mf$mo_energy) && nrow(mf$mo_energy) == 2)
  cols <- list(); frs <- list()
  if (unrestricted) {
    if (!is.null(fragments)) stop("fragments need a restricted result (RHF, ROHF, RKS, ROKS); ",
                                  "for open shells use ROHF.", call. = FALSE)
    for (s in 1:2) {
      sp <- c("alpha", "beta")[s]
      vs <- .mo_valence_flags(mol, .mo_part(mf$mo_coeff, s), .mo_part(mf$mo_energy, s), .mo_part(mf$mo_occ, s), vcache)
      col <- .mo_window(.mo_column(mol, .mo_part(mf$mo_coeff, s), .mo_part(mf$mo_energy, s), .mo_part(mf$mo_occ, s)),
                     core_cutoff, n_virtual, if (virtuals == "valence") vs)
      col$valence <- as.vector(vs)[col$orbital]
      col$column <- paste(.mo_formula(mol), c("\u03B1", "\u03B2")[s]); col$side <- "right"; col$key <- sp
      col$centre <- c(1, 3.2)[s]; col$spin <- sp
      cols[[sp]] <- col
    }
  } else {
    C <- mf$mo_coeff
    vm <- .mo_valence_flags(mol, C, mf$mo_energy, mf$mo_occ, vcache)
    col <- .mo_window(.mo_column(mol, C, mf$mo_energy, mf$mo_occ), core_cutoff, n_virtual,
                   if (virtuals == "valence") vm)
    col$valence <- as.vector(vm)[col$orbital]
    col$column <- .mo_formula(mol); col$side <- "right"; col$key <- "molecule"; col$centre <- 3; col$spin <- "both"
    cols$molecule <- col
    if (!is.null(fragments)) {
      if (length(fragments) > 2) stop("give one or two fragments (left and right).", call. = FALSE)
      nm <- names(fragments) %||% paste("fragment", seq_along(fragments))
      for (k in seq_along(fragments)) {
        fr <- .mo_fragment_orbitals(mol, fragments[[k]], nm[k], vcache)
        fc <- .mo_window(fr$column, core_cutoff, n_virtual, if (virtuals == "valence") fr$valence)
        fc$valence <- fr$valence[fc$orbital]
        # side levels: the valence (or windowed) ones, plus every other fragment
        # orbital that contributes at least `threshold` to a molecular orbital shown
        frs[[k]] <- fr
        cols[[paste0("f", k)]] <- fc
        fc$column <- nm[k]; fc$side <- c("left", "right")[k]; fc$key <- paste0("f", k)
        fc$centre <- c(0.6, 5.4)[k]; fc$spin <- "both"
        cols[[fc$key[1]]] <- fc
      }
      pops <- .mo_fragment_populations(mol, C, frs, fragments)
      for (k in seq_along(frs)) {
        Pk <- pops[[k]][, col$orbital, drop = FALSE]
        need <- which(apply(Pk, 1, max) >= threshold)
        fc <- cols[[paste0("f", k)]]
        add <- setdiff(need, fc$orbital)
        if (length(add)) {
          ex <- frs[[k]]$column[add, , drop = FALSE]
          ex$valence <- frs[[k]]$valence[add]
          for (nmc in setdiff(names(fc), names(ex))) ex[[nmc]] <- fc[[nmc]][1]
          fc <- rbind(fc, ex[, names(fc)])
          fc <- fc[order(fc$energy), , drop = FALSE]
        }
        cols[[paste0("f", k)]] <- fc
      }
    }
  }
  yr <- diff(range(unlist(lapply(cols, function(cl) cl$energy)))) * f_e
  yr <- max(yr, 1e-3)
  for (k in names(cols)) {
    cl <- .mo_layout_levels(cols[[k]], cols[[k]]$centre[1], degenerate, dy = 0.009 * yr / f_e)
    cols[[k]] <- .mo_electrons(cl, cl$spin[1])
  }
  lev <- do.call(rbind, cols); rownames(lev) <- NULL
  lev$y <- lev$energy * f_e
  lev$dyp <- lev$dy * f_e
  lev$shift <- 0
  if (isTRUE(separate)) for (k in unique(lev$key)) {
    j <- lev$key == k
    lev$shift[j] <- .mo_separate_levels(lev[j, ], gap = 0.06 * yr)
  }
  lev$yp <- lev$y + lev$shift + lev$dyp
  lev$colour <- ifelse(lev$nk > 1 & nzchar(lev$comp), lev$comp,
                       ifelse(lev$occupation > 0, "occupied", "virtual"))
  lev$hover <- sprintf("%s %s%s<br>orbital %d<br>%.4f %s<br>occupation %.2f", lev$column, lev$label,
                       ifelse(nzchar(lev$comp), paste0(" (", lev$comp, ")"), ""),
                       lev$orbital, lev$y, ulab, lev$occupation)
  lev$q <- NA_real_
  if (length(frs)) {
    im <- which(lev$key == "molecule")
    shown <- vapply(lev$orbital[im], function(j) sum(vapply(seq_along(frs), function(k) {
      fo <- lev$orbital[lev$key == paste0("f", k)]
      v <- pops[[k]][fo, j]; sum(v[v >= threshold])
    }, 0)), 0)
    lev$hover[im] <- paste0(lev$hover[im], sprintf("<br>%.0f %% of the orbital drawn as lines", 100 * shown))
  }
  if (length(frs)) {
    A <- frs[[1]]$idx; B <- if (length(frs) == 2) frs[[2]]$idx else setdiff(seq_len(mol$nao), A)
    im <- which(lev$key == "molecule")
    atA <- fragments[[1]]; atB <- if (length(frs) == 2) fragments[[2]] else setdiff(seq_len(mol$natm), atA)
    qall <- .mo_overlap_population(mol, C, attr(vm, "minimal"), atA, atB)
    lev$q[im] <- qall[lev$orbital[im]]
    lev$hover[im] <- paste0(lev$hover[im], sprintf("<br>overlap population %+.3f", lev$q[im]))
  }
  moved <- abs(lev$shift) > 1e-9
  lev$hover[moved] <- paste0(lev$hover[moved], "<br>(drawn shifted for clarity)")
  stub <- 0.1
  # correlation lines: solid stub at the end of each level, dashed between the stubs
  links <- NULL
  if (length(frs)) {
    m <- cols$molecule
    for (k in seq_along(frs)) {
      fc <- cols[[paste0("f", k)]]
      W <- pops[[k]][fc$orbital, m$orbital, drop = FALSE]     # share of each fragment orbital
      ij <- which(W >= threshold, arr.ind = TRUE)
      if (!nrow(ij)) next
      fl <- fc[ij[, 1], ]; ml <- m[ij[, 2], ]
      fl$ypd <- lev$yp[match(paste(fc$key[1], fl$orbital), paste(lev$key, lev$orbital))]
      ml$ypd <- lev$yp[match(paste("molecule", ml$orbital), paste(lev$key, lev$orbital))]
      left <- fc$side[1] == "left"
      links <- rbind(links, data.frame(
        xa = if (left) fl$x1 else fl$x0, ya = fl$ypd,
        xb = if (left) ml$x0 else ml$x1, yb = ml$ypd,
        dir = if (left) 1 else -1, weight = W[ij],
        comp = ifelse(fl$nk > 1 & nzchar(fl$comp), fl$comp, ifelse(ml$nk > 1 & nzchar(ml$comp), ml$comp, ""))))
    }
  }
  p <- ggplot2::ggplot()
  if (!is.null(links)) {
    links$xa2 <- links$xa + links$dir * stub; links$xb2 <- links$xb - links$dir * stub
    shade <- grDevices::grey(0.70 - 0.45 * pmin(1, (links$weight - threshold) / max(0.6 - threshold, 1e-9)))
    shade <- ifelse(nzchar(links$comp) & links$comp %in% names(.mo_component_colours),
                    .mo_component_colours[links$comp], shade)
    ends <- unique(rbind(data.frame(x = links$xa, xe = links$xa2, y = links$ya),
                         data.frame(x = links$xb, xe = links$xb2, y = links$yb)))
    p <- p +
      ggplot2::geom_segment(data = links, ggplot2::aes(x = .data$xa2, y = .data$ya, xend = .data$xb2, yend = .data$yb),
                            colour = shade, linetype = "dashed", linewidth = 0.4) +
      ggplot2::geom_segment(data = ends, ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xe, yend = .data$y),
                            colour = "grey35", linewidth = 0.5)
  }
  # optional annotations at the far right: HOMO/LUMO and bonding character
  if (isTRUE(annotate)) {
    m <- if (unrestricted) NULL else lev[lev$key == "molecule", , drop = FALSE]
    if (!is.null(m)) {
      tag <- rep("", nrow(m))
      occd <- which(m$occupation > 0); virt <- which(m$occupation == 0)
      if (length(occd)) tag[occd[which.max(m$energy[occd])]] <- "HOMO"
      if (length(virt)) tag[virt[which.min(m$energy[virt])]] <- "LUMO"
      if (length(frs) == 2) {
        A <- frs[[1]]$idx; B <- frs[[2]]$idx
      } else if (length(frs) == 1) {
        A <- frs[[1]]$idx; B <- setdiff(seq_len(mol$nao), A)
      } else A <- B <- NULL
      if (!is.null(A)) {
        q <- m$q
        char <- ifelse(q > 0.1, "bonding", ifelse(q < -0.1, "antibonding", "nonbonding"))
        char[!m$valence] <- ""                    # no chemical label on basis-set virtuals
        tag <- ifelse(nzchar(tag) & nzchar(char), paste0(tag, ", ", char), paste0(tag, char))
      }
      keep <- nzchar(tag) & !duplicated(m$group)
      if (any(keep)) {
        a <- m[keep, ]; a$tag <- tag[keep]
        xr <- max(lev$x1) + 0.9
        a$ylab <- .mo_spread(a$yp, 0.045 * yr)
        a$xs <- vapply(seq_len(nrow(a)), function(i) max(m$x1[m$group == a$group[i]]), 0)
        p <- p + ggplot2::geom_segment(data = a, ggplot2::aes(x = .data$xs + 0.05, y = .data$yp,
                                       xend = xr - 0.05, yend = .data$ylab),
                                       colour = "grey80", linetype = "dashed", linewidth = 0.3) +
          ggplot2::geom_text(data = a, ggplot2::aes(x = xr, y = .data$ylab, label = .data$tag),
                             hjust = 0, size = 3, colour = "grey30")
      }
    }
  }
  pal <- c(occupied = "#2166ac", virtual = "grey55", .mo_component_colours)
  p <- p + suppressWarnings(ggplot2::geom_segment(data = lev,
             ggplot2::aes(x = .data$x0, xend = .data$x1, y = .data$yp, yend = .data$yp,
                          colour = .data$colour, text = .data$hover), linewidth = 1.2)) +
    ggplot2::scale_colour_manual(values = pal, breaks = intersect(names(pal), unique(lev$colour)), name = NULL)
  if (electrons) {
    H <- .mo_harpoons(lev, L = 0.045 * yr, bx = 0.024, by = 0.014 * yr, sep = 0.03, degenerate = degenerate)
    if (!is.null(H)) p <- p + ggplot2::geom_segment(data = H, ggplot2::aes(x = .data$x, y = .data$y,
                                  xend = .data$xend, yend = .data$yend), linewidth = 0.45, colour = "black")
  }
  if (labels) {
    g <- lev[!duplicated(lev[, c("key", "group")]) & lev$label != "", ]
    in_set <- function(i) lev$key == g$key[i] & lev$group == g$group[i]
    # the middle column has correlation lines on both sides: its labels go under
    # the right end of the level, where neither lines nor arrows are drawn
    under <- g$key == "molecule" & length(frs) > 0
    g$x1s <- vapply(seq_len(nrow(g)), function(i) max(lev$x1[in_set(i)]), 0)
    g$ylev <- vapply(seq_len(nrow(g)), function(i) min(lev$yp[in_set(i)]), 0)
    g$lx <- ifelse(g$side == "left",
                   vapply(seq_len(nrow(g)), function(i) min(lev$x0[in_set(i)]), 0) - 0.08,
                   ifelse(under, g$x1s - 0.01, g$x1s + 0.08))
    g$ly <- ifelse(under, g$ylev - 0.012 * yr,
                   vapply(seq_len(nrow(g)), function(i) mean(lev$yp[in_set(i)]), 0))
    g$hj <- ifelse(g$side == "left" | under, 1, 0)
    g$vj <- ifelse(under, 1, 0.5)
    # a label under its level is crowded when another level of the column (or the
    # label of a level just above) falls into the band the text occupies; crowded
    # labels move out to the right, below their level, with a diagonal leader
    th <- 0.04 * yr
    g$out <- rep(FALSE, nrow(g)); g$up <- rep(FALSE, nrow(g))
    if (any(under)) {
      ym <- lev$yp[lev$key == "molecule"]; gm <- lev$group[lev$key == "molecule"]
      for (i in which(under)) {
        others <- ym[gm != g$group[i]]
        g$out[i] <- any(others < g$ylev[i] + 1e-9 & others > g$ly[i] - th)
        g$up[i] <- g$out[i]                       # blocked by a level just below
      }
      # a label also may not run into the label of the set directly below
      iu <- which(under & !g$out); iu <- iu[order(g$ly[iu])]
      if (length(iu) > 1) for (t in seq_along(iu)[-1]) {
        if (g$ly[iu[t]] - th < g$ly[iu[t - 1]]) g$out[iu[t]] <- TRUE
      }
      j <- which(g$out)
      if (length(j)) {
        g$lx[j] <- g$x1s[j] + 0.24
        g$hj[j] <- 0; g$vj[j] <- 0.5
        # crowded from below: the label goes up and to the right; otherwise down and to the right
        g$ly[j] <- .mo_spread(ifelse(g$up[j], g$ylev[j] + 0.045 * yr, g$ylev[j] - 0.055 * yr), 0.045 * yr)
        p <- p + ggplot2::geom_segment(data = g[j, , drop = FALSE],
          ggplot2::aes(x = .data$x1s + 0.01, y = .data$ylev, xend = .data$lx - 0.015, yend = .data$ly),
          colour = "grey50", linewidth = 0.3)
      }
    }
    side_lab <- !under
    for (k in unique(g$key[side_lab])) { j <- side_lab & g$key == k; g$ly[j] <- .mo_spread(g$ly[j], 0.04 * yr) }
    g$txt <- .mo_orbital_label(g$label, html)
    p <- p + ggplot2::geom_text(data = g, ggplot2::aes(x = .data$lx, y = .data$ly, label = .data$txt,
                                hjust = .data$hj, vjust = .data$vj), size = 3.2, colour = "grey20", parse = !html)
  }
  heads <- do.call(rbind, lapply(cols, function(cl) data.frame(column = cl$column[1], x = cl$centre[1])))
  xl <- .mo_formula_label(heads$column, html)
  p <- p + ggplot2::scale_x_continuous(breaks = heads$x,
                                       labels = if (html) xl else parse(text = xl),
                                       expand = ggplot2::expansion(add = c(0.6, if (isTRUE(annotate)) 1.6 else 0.6))) +
    ggplot2::labs(x = NULL, y = paste0("Orbital energy (", ulab, ")"), caption = .mo_shift_caption(lev, ulab, html)) +
    ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(size = 12, face = "bold"), legend.position = "bottom",
                   plot.caption = ggplot2::element_text(size = 8, colour = "grey35", hjust = 0))
  levels_out <- data.frame(column = lev$column, orbital = lev$orbital, label = lev$label,
                           component = lev$comp, energy = lev$energy,
                           occupation = lev$occupation, overlap_population = lev$q)
  if (html) {
    if (!requireNamespace("plotly", quietly = TRUE)) {
      stop("interactive = TRUE needs the 'plotly' package.", call. = FALSE)
    }
    w <- plotly::ggplotly(p, tooltip = "text")
    w <- plotly::layout(w, xaxis = list(tickvals = heads$x, ticktext = xl))
    attr(w, "levels") <- levels_out
    return(w)
  }
  attr(p, "levels") <- levels_out
  p
}
