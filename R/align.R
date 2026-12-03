#' Superpose two protein structures
#'
#' `align_structures()` superposes `x` on `reference` by their Calpha atoms,
#' e.g. an AlphaFold model on a PDB entry, or two PDB entries of one
#' protein. The residues are matched by a global sequence alignment with free
#' end gaps (a PDB entry often holds only part of the UniProt sequence, and
#' the residue numbers may differ). The superposition (Kabsch) is refined in
#' `cycles` rounds that drop pairs farther apart than `reject` times the
#' current RMSD, so that flexible loops and termini do not spoil the fit of
#' the core.
#'
#' Show the result with [NGLVieweR_structure()] and [addStructure()]; with
#' `color = "deviation"` the moved structure is coloured by the per-residue
#' Calpha distance.
#'
#' @param x Structure to move (`ouroboros_structure`, file path or text).
#' @param reference Structure to superpose on.
#' @param chain,ref_chain Chains of `x` and `reference` (default: the first
#'   chain of each).
#' @param cycles Refinement cycles.
#' @param reject Outlier rejection threshold, in units of the current RMSD.
#' @return An `ouroboros_alignment` list: `structure` (`x` moved, as PDB
#'   text), `reference`, `residues` (aligned pairs: `chain_ref`, `resno_ref`,
#'   `resname_ref`, `chain`, `resno`, `resname`, `distance` in Angstrom,
#'   `core`, and `b`, the B-factor or pLDDT of `x`), `rmsd` (all pairs),
#'   `rmsd_core`, `n_aligned`, `n_core`, `identity` (fraction of identical
#'   aligned residues), `rotation` and `translation` (`x_new = R x + t`).
#' @references W. Kabsch, A solution for the best rotation to relate two sets
#'   of vectors, Acta Cryst. A32, 922 (1976). \doi{10.1107/S0567739476001873}
#' @examples
#' \dontrun{
#' pdb <- rcsb_structure("3RY2")
#' af <- uniprot_structure("P22629", source = "alphafold")
#' al <- align_structures(af, pdb)
#' al
#' NGLVieweR_structure(pdb, color = "lightgrey") |> addStructure(al, color = "deviation")
#' }
#' @export
align_structures <- function(x, reference, chain = NULL, ref_chain = NULL, cycles = 5,
                             reject = 2) {
  if (!inherits(x, "ouroboros_structure")) x <- read_structure(x)
  if (!inherits(reference, "ouroboros_structure")) reference <- read_structure(reference)
  ax <- structure_atoms(x)
  ar <- structure_atoms(reference)
  ca_x <- .ca_atoms(ax)
  ca_r <- .ca_atoms(ar)
  chain <- chain %||% ca_x$chain[1]
  ref_chain <- ref_chain %||% ca_r$chain[1]
  ca_x <- ca_x[ca_x$chain == chain, , drop = FALSE]
  ca_r <- ca_r[ca_r$chain == ref_chain, , drop = FALSE]
  if (nrow(ca_x) < 3 || nrow(ca_r) < 3) {
    stop("align_structures: fewer than 3 Calpha atoms in a chain.", call. = FALSE)
  }
  seq1 <- function(r) { s <- .aa1[r]; s[is.na(s)] <- "X"; unname(s) }
  pairs <- .align_sequences(seq1(ca_x$resname), seq1(ca_r$resname))
  if (nrow(pairs) < 3) stop("align_structures: the sequences do not align.", call. = FALSE)
  px <- as.matrix(ca_x[pairs[, 1], c("x", "y", "z")])
  pr <- as.matrix(ca_r[pairs[, 2], c("x", "y", "z")])
  core <- rep(TRUE, nrow(pairs))
  for (k in seq_len(cycles + 1L)) {
    fit <- .kabsch(px[core, , drop = FALSE], pr[core, , drop = FALSE])
    moved <- px %*% t(fit$rotation) + rep(fit$translation, each = nrow(px))
    dist <- sqrt(rowSums((moved - pr)^2))
    rms <- sqrt(mean(dist[core]^2))
    new <- dist <= max(reject * rms, 0.5)
    if (k > cycles || identical(new, core) || sum(new) < 3) break
    core <- new
  }
  xyz <- as.matrix(ax[c("x", "y", "z")]) %*% t(fit$rotation) +
    rep(fit$translation, each = nrow(ax))
  ax$x <- xyz[, 1]; ax$y <- xyz[, 2]; ax$z <- xyz[, 3]
  moved_s <- .structure(.pdb_text(ax, title = x$title), "pdb", x$source, x$id, x$title)
  moved_s$accession <- x$accession %||% ""
  moved_s$plddt <- x$plddt %||% NA_real_
  res <- data.frame(chain_ref = ca_r$chain[pairs[, 2]], resno_ref = ca_r$resno[pairs[, 2]],
                    resname_ref = ca_r$resname[pairs[, 2]], chain = ca_x$chain[pairs[, 1]],
                    resno = ca_x$resno[pairs[, 1]], resname = ca_x$resname[pairs[, 1]],
                    distance = dist, core = core, b = ca_x$b[pairs[, 1]],
                    stringsAsFactors = FALSE)
  structure(list(structure = moved_s, reference = reference, residues = res,
                 rmsd = sqrt(mean(dist^2)), rmsd_core = sqrt(mean(dist[core]^2)),
                 n_aligned = nrow(res), n_core = sum(core),
                 identity = mean(res$resname == res$resname_ref),
                 rotation = fit$rotation, translation = fit$translation),
            class = "ouroboros_alignment")
}

#' @export
print.ouroboros_alignment <- function(x, ...) {
  s <- x$structure; r <- x$reference
  cat("<ouroboros_alignment> ", s$source, " ", s$id, " chain ", x$residues$chain[1],
      " on ", r$source, " ", r$id, " chain ", x$residues$chain_ref[1], "\n", sep = "")
  cat(sprintf("  %d aligned residues (%.0f%% identical); Calpha RMSD %.2f A, core %.2f A (%d residues)\n",
              x$n_aligned, 100 * x$identity, x$rmsd, x$rmsd_core, x$n_core))
  far <- x$residues[order(-x$residues$distance), ][seq_len(min(5, nrow(x$residues))), ]
  cat("  largest deviations: ", paste0(far$resname_ref, far$resno_ref, " ",
                                       sprintf("%.1f", far$distance), " A", collapse = ", "),
      "\n", sep = "")
  invisible(x)
}

#' Add a structure to a widget
#'
#' Adds a second structure, e.g. the moved structure of an
#' [align_structures()] result, to a widget from [NGLVieweR_structure()].
#'
#' @param NGLVieweR An NGLVieweR widget.
#' @param x An `ouroboros_structure`, an `ouroboros_alignment` (its moved
#'   structure), or a file path or text.
#' @param representation NGL representation of the polymer.
#' @param color NGL colour scheme or a colour name; `"plddt"` (AlphaFold DB
#'   colours) and, for alignments, `"deviation"` (Calpha distance, white 0 A
#'   to red `max_deviation` A) are also accepted. By default AlphaFold models
#'   are coloured by pLDDT and other structures by chain.
#' @param ligands Show ligands as ball-and-stick.
#' @param param Further NGL parameters of the representation.
#' @param max_deviation Upper end of the deviation colour scale (Angstrom).
#' @param name Name of the NGL component.
#' @param material Material preset, see [ngl_material()].
#' @return The widget.
#' @export
addStructure <- function(NGLVieweR, x, representation = "cartoon", color = NULL,
                         ligands = TRUE, param = list(), max_deviation = 3, name = NULL,
                         material = "default") {
  if (inherits(x, "ouroboros_alignment")) {
    s <- x$structure
    if (identical(color, "deviation")) {
      a <- structure_atoms(s)
      d <- x$residues
      a$b <- d$distance[match(paste(a$chain, a$resno), paste(d$chain, d$resno))]
      a$b[is.na(a$b)] <- max_deviation
      s$data <- .pdb_text(a, title = s$title)
    }
  } else {
    if (identical(color, "deviation")) {
      stop("addStructure: color = \"deviation\" needs an align_structures() result.",
           call. = FALSE)
    }
    s <- if (inherits(x, "ouroboros_structure")) x else read_structure(x)
  }
  colour <- if (identical(color, "deviation")) {
    list(colorScheme = "bfactor", colorScale = I(c("white", "red")),
         colorDomain = I(c(0, max_deviation)))
  } else .structure_colour(color, s$source)
  reps <- list(list(type = representation,
                    param = utils::modifyList(c(list(sele = "polymer"), colour),
                                              .with_material(param, material))))
  if (ligands) {
    reps <- c(reps, list(list(type = "ball+stick",
                              param = list(sele = "ligand", colorScheme = "element"))))
  }
  .add_action(NGLVieweR, list(type = "structure", name = name %||% s$id %||% "structure",
                              ext = s$format, data = s$data, representations = reps))
}

# ---- internal ---------------------------------------------------------------

# Optimal rotation and translation taking p onto q (rows are points)
.kabsch <- function(p, q) {
  cp <- colMeans(p); cq <- colMeans(q)
  h <- crossprod(sweep(p, 2, cp), sweep(q, 2, cq))
  s <- svd(h)
  d <- sign(det(s$v %*% t(s$u)))
  rot <- s$v %*% diag(c(1, 1, d)) %*% t(s$u)
  list(rotation = rot, translation = as.vector(cq - rot %*% cp))
}

# Global alignment with free end gaps; returns matched index pairs [i, j]
.align_sequences <- function(a, b, match = 2, mismatch = -1, gap = -2) {
  n <- length(a); m <- length(b)
  s <- matrix(0, n + 1, m + 1)
  tb <- matrix(0L, n + 1, m + 1)
  sub <- ifelse(outer(a, b, "=="), match, mismatch)
  for (i in seq_len(n)) {
    for (j in seq_len(m)) {
      v <- c(s[i, j] + sub[i, j], s[i, j + 1] + gap, s[i + 1, j] + gap)
      k <- which.max(v)
      s[i + 1, j + 1] <- v[k]
      tb[i + 1, j + 1] <- k
    }
  }
  # free end gaps: start from the best cell in the last row or column
  if (max(s[n + 1, ]) >= max(s[, m + 1])) {
    i <- n; j <- which.max(s[n + 1, ]) - 1L
  } else {
    i <- which.max(s[, m + 1]) - 1L; j <- m
  }
  out <- matrix(0L, 0, 2)
  while (i > 0 && j > 0) {
    k <- tb[i + 1, j + 1]
    if (k == 1L) { out <- rbind(out, c(i, j)); i <- i - 1L; j <- j - 1L }
    else if (k == 2L) i <- i - 1L
    else j <- j - 1L
  }
  out[rev(seq_len(nrow(out))), , drop = FALSE]
}

#' Superpose a molecule on a reference by matching atoms
#'
#' Finds which heavy atoms of `x` correspond to heavy atoms of `reference`
#' from the bond graphs (same element, every bond of `x` also a bond of the
#' reference; the reference may have more atoms, e.g. a nucleotide for a
#' nucleobase or a whole base pair from a DNA structure), takes the match
#' with the smallest RMSD and superposes `x` on it with the Kabsch
#' algorithm. This places e.g. a benchmark geometry of a base pair into a
#' crystal structure, and names its atoms.
#'
#' @param x The molecule to move (anything [as_molecule()] accepts).
#' @param reference The molecule to superpose on.
#' @param labels Copy the labels of the matched reference atoms to `x`.
#'   Hydrogens take the label of the nearest reference hydrogen on the
#'   matched heavy atom (when the reference has hydrogens).
#' @param bond_orders Copy the bond orders of the reference (e.g. the
#'   Kekule structure of an RCSB chemical component, [rcsb_chem_comp()]) to
#'   the bonds between matched heavy atoms.
#' @param max_matches Largest number of graph matches to compare.
#' @return `x` with new coordinates (and labels). `attr(, "alignment")` is a
#'   list with `rmsd` (Angstrom, over the matched heavy atoms), `map` (a data
#'   frame of matched atom numbers `atom`, `reference`) and the `rotation`
#'   and `translation` applied.
#' @references Kabsch W (1976). A solution for the best rotation to relate
#'   two sets of vectors. Acta Cryst A 32, 922-923.
#'   \doi{10.1107/S0567739476001873}
#' @export
align_molecule <- function(x, reference, labels = TRUE, bond_orders = labels,
                           max_matches = 5000) {
  m <- as_molecule(x)
  r <- as_molecule(reference)
  hx <- which(m$symbol != "H")
  hr <- which(r$symbol != "H")
  heavy_nb <- function(mol, h) {
    nb <- .neighbours(nrow(mol), .bonds_or_guess(mol))
    lapply(nb[h], function(v) match(v[v %in% h], h))
  }
  maps <- .match_subgraph(m$symbol[hx], heavy_nb(m, hx), r$symbol[hr], heavy_nb(r, hr),
                          max_matches)
  if (!length(maps)) stop("align_molecule: no match of the heavy atoms of 'x' in ",
                          "'reference'.", call. = FALSE)
  P <- as.matrix(m[hx, c("x", "y", "z")])
  best <- NULL
  for (mp in maps) {
    Q <- as.matrix(r[hr[mp], c("x", "y", "z")])
    k <- .kabsch(P, Q)
    fit <- sweep(P %*% t(k$rotation), 2, k$translation, "+")
    rmsd <- sqrt(mean(rowSums((fit - Q)^2)))
    if (is.null(best) || rmsd < best$rmsd) best <- c(k, list(rmsd = rmsd, map = mp))
  }
  xyz <- sweep(as.matrix(m[c("x", "y", "z")]) %*% t(best$rotation), 2, best$translation, "+")
  m$x <- xyz[, 1]; m$y <- xyz[, 2]; m$z <- xyz[, 3]
  ref_idx <- hr[best$map]
  if (labels) {
    m$label[hx] <- r$label[ref_idx]
    rh <- which(r$symbol == "H")
    if (length(rh)) {
      nbm <- .neighbours(nrow(m), .bonds_or_guess(m))
      nbr <- .neighbours(nrow(r), .bonds_or_guess(r))
      used <- integer()
      for (h in which(m$symbol == "H")) {
        heavy <- nbm[[h]][nbm[[h]] %in% hx]
        if (length(heavy) != 1) next
        cand <- setdiff(intersect(nbr[[ref_idx[match(heavy, hx)]]], rh), used)
        if (!length(cand)) {
          # no reference hydrogen there (e.g. H in place of a sugar): H + the
          # heavy atom's number, N9 -> H9
          num <- sub("^(.*[^0-9A-Za-z])?[A-Z][a-z]?", "", m$label[heavy])
          if (nzchar(num) && grepl("^[0-9]", num)) {
            m$label[h] <- paste0(sub("^((.*[^0-9A-Za-z])?).*$", "\\1", m$label[heavy]), "H", num)
          }
          next
        }
        d <- colSums((t(as.matrix(r[cand, c("x", "y", "z")])) - xyz[h, ])^2)
        pick <- cand[which.min(d)]
        m$label[h] <- r$label[pick]
        used <- c(used, pick)
      }
    }
  }
  if (bond_orders) {
    bm <- .bonds_or_guess(m)
    br <- .bonds_or_guess(r)
    key <- function(i, j) paste(pmin(i, j), pmax(i, j))
    ord_r <- stats::setNames(br$order, key(br$from, br$to))
    to_ref <- integer(nrow(m))
    to_ref[hx] <- ref_idx
    k <- key(to_ref[bm$from], to_ref[bm$to])
    hit <- to_ref[bm$from] > 0 & to_ref[bm$to] > 0 & k %in% names(ord_r)
    bm$order[hit] <- ord_r[k[hit]]
    attr(m, "bonds") <- bm
  }
  attr(m, "alignment") <- list(rmsd = best$rmsd,
                               map = data.frame(atom = hx, reference = ref_idx),
                               rotation = best$rotation, translation = best$translation)
  m
}

# All maps of graph A into graph B (element-labelled, adjacency lists of
# indices within each graph) with every edge of A an edge of B; A's atoms
# in breadth-first order so each new atom has a matched neighbour
.match_subgraph <- function(ea, nba, eb, nbb, max_matches = 5000) {
  na <- length(ea)
  ord <- integer()
  left <- seq_len(na)
  while (length(left)) {
    start <- left[which.max(lengths(nba[left]))]
    queue <- start
    seen <- start
    while (length(queue)) {
      j <- queue[1]; queue <- queue[-1]
      ord <- c(ord, j)
      new <- setdiff(nba[[j]], seen)
      seen <- c(seen, new)
      queue <- c(queue, new)
    }
    left <- setdiff(left, ord)
  }
  degb <- lengths(nbb)
  out <- list()
  map <- integer(na)
  rec <- function(k) {
    if (length(out) >= max_matches) return(invisible())
    if (k > na) {
      out[[length(out) + 1]] <<- map
      return(invisible())
    }
    a <- ord[k]
    done <- nba[[a]][map[nba[[a]]] > 0]
    cand <- if (length(done)) Reduce(intersect, lapply(map[done], function(j) nbb[[j]])) else
      seq_along(eb)
    cand <- cand[eb[cand] == ea[a] & degb[cand] >= length(nba[[a]]) & !(cand %in% map)]
    for (cnd in cand) {
      map[a] <<- cnd
      rec(k + 1)
      map[a] <<- 0L
    }
  }
  rec(1)
  out
}

#' Rotate and translate a structure
#'
#' Applies \eqn{p' = R p + t}{p' = R p + t} to every atom of a structure,
#' e.g. to move a crystal structure into the frame of a molecule placed with
#' [align_molecule()]: with that function's `rotation` `R` and `translation`
#' `t`, `inverse = TRUE` applies \eqn{R^T (p - t)}{t(R) (p - t)}, which
#' takes the reference into the molecule's original frame.
#'
#' @param x An `ouroboros_structure` (or anything [read_structure()]
#'   accepts).
#' @param rotation 3 x 3 rotation matrix.
#' @param translation Translation vector (Angstrom).
#' @param inverse Apply the inverse transformation.
#' @return The moved structure (PDB format).
#' @export
transform_structure <- function(x, rotation = diag(3), translation = c(0, 0, 0),
                                inverse = FALSE) {
  if (!inherits(x, "ouroboros_structure")) x <- read_structure(x)
  a <- structure_atoms(x)
  xyz <- as.matrix(a[c("x", "y", "z")])
  xyz <- if (inverse) sweep(xyz, 2, translation) %*% rotation else
    sweep(xyz %*% t(rotation), 2, translation, "+")
  a$x <- xyz[, 1]; a$y <- xyz[, 2]; a$z <- xyz[, 3]
  s <- .structure(.pdb_text(a, title = x$title), "pdb", x$source, x$id, x$title)
  s$accession <- x$accession %||% ""
  s$plddt <- x$plddt %||% NA_real_
  s
}
