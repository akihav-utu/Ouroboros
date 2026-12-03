#' Read and write MOL2 files
#'
#' MOL2 (Tripos) files hold atoms with SYBYL atom types (`C.ar`, `N.am`,
#' `O.co2`, ...) and partial charges, bonds with types `1`, `2`, `3`, `ar`
#' (aromatic), `am` (amide), `du`, `un` and `nc`, and optionally a
#' substructure (residue) table. They are common in docking and force-field
#' work. One file may hold several molecules (`@<TRIPOS>MOLECULE` records).
#'
#' `read_mol2()` takes the element from the atom type (the part before the
#' dot; the atom name when the type is `Du`, `Any`, ...); lone pairs (`LP`)
#' are dropped. Bond orders follow [molecule()]: `ar` becomes 4 (aromatic),
#' `am`, `du` and `un` become 1, `nc` (not connected) is dropped. The atom
#' names become `label`; the SYBYL types and partial charges are kept in the
#' extra columns `atom_type` and `partial_charge` (the latter only when the
#' file has charges). MOL2 has no formal-charge field. They are read from a
#' `@<TRIPOS>UNITY_ATOM_ATTR` section when there is one (as written by Open
#' Babel and `write_mol2()`); otherwise `N.4` atoms get +1, and in
#' carboxylate and phosphate groups (`O.co2`) one oxygen keeps a double bond
#' and the others get a single bond and charge -1.
#'
#' `write_mol2()` assigns SYBYL atom types from the element, bond orders,
#' formal charges and neighbours (aromatic `.ar` needs aromatic bonds, order
#' 4; Kekulé structures are typed `.2`), marks amide C-N bonds `am` and
#' carboxylate C-O bonds `ar`, and writes formal charges to
#' `@<TRIPOS>UNITY_ATOM_ATTR`. Bonds are guessed with [guess_bonds()] when the
#' molecule has none (all single). The types are good for display and for
#' reading the file back; they are not a force-field typing.
#'
#' @param x For `read_mol2()`: a file path or the file contents. For
#'   `write_mol2()`: anything [as_molecule()] accepts.
#' @param record Which molecule of a multi-molecule file to read (1-based).
#' @param file `NULL` to return the text, or a file path to write.
#' @param title Molecule name; defaults to the molecule's `title`.
#' @param charges Partial charges to write; defaults to the column
#'   `partial_charge` when present, otherwise none (`NO_CHARGES`).
#' @param resname Substructure (residue) name.
#' @return `read_mol2()`: an `ouroboros_molecule` with the extra columns
#'   `atom_type` and (with charges) `partial_charge`. `write_mol2()`: the
#'   MOL2 text (invisibly when `file` is given).
#' @seealso [read_sdf()], [write_pdb()], [molecule_inchi()].
#' @examples
#' acetate <- molecule(c("C", "C", "O", "O", "H", "H", "H"),
#'   x = c(0, 1.52, 2.15, 2.15, -0.36, -0.36, -0.36),
#'   y = c(0, 0, 1.09, -1.09, 1.03, -0.51, -0.51),
#'   z = c(0, 0, 0, 0, 0, 0.89, -0.89),
#'   formal_charge = c(0, 0, 0, -1, 0, 0, 0),
#'   bonds = data.frame(from = c(1, 2, 2, 1, 1, 1), to = c(2, 3, 4, 5, 6, 7),
#'                      order = c(1, 2, 1, 1, 1, 1)), title = "acetate")
#' txt <- write_mol2(acetate)
#' cat(txt)
#' read_mol2(txt)
#' @export
read_mol2 <- function(x, record = 1) {
  lines <- .read_text(x)
  starts <- grep("^@<TRIPOS>MOLECULE", lines)
  if (!length(starts)) stop("read_mol2: no @<TRIPOS>MOLECULE record.", call. = FALSE)
  if (record < 1 || record > length(starts)) {
    stop("read_mol2: record ", record, " not found (", length(starts), " records).",
         call. = FALSE)
  }
  stops <- c(starts[-1] - 1, length(lines))
  rec <- lines[starts[record]:stops[record]]
  heads <- grep("^@<TRIPOS>", rec)
  section <- function(name) {
    i <- which(rec == paste0("@<TRIPOS>", name) | startsWith(rec, paste0("@<TRIPOS>", name, " ")))
    if (!length(i)) return(NULL)
    end <- c(heads[heads > i[1]], length(rec) + 1)[1] - 1
    s <- if (end > i[1]) rec[(i[1] + 1):end] else character()
    s <- trimws(s)
    s[nzchar(s) & !startsWith(s, "#")]
  }
  mol <- trimws(rec[seq(2, length.out = 4)])
  title <- if (is.na(mol[1]) || mol[1] == "*****") "" else mol[1]
  charge_type <- if (is.na(mol[4])) "NO_CHARGES" else toupper(mol[4])
  at <- section("ATOM")
  if (!length(at)) stop("read_mol2: no atoms in record ", record, ".", call. = FALSE)
  tok <- strsplit(at, "\\s+")
  ids <- vapply(tok, function(t) as.integer(t[1]), 0L)
  name <- vapply(tok, `[`, "", 2)
  xyz <- t(vapply(tok, function(t) as.numeric(t[3:5]), numeric(3)))
  type <- vapply(tok, `[`, "", 6)
  q <- vapply(tok, function(t) if (length(t) >= 9) as.numeric(t[9]) else NA_real_, 0)
  lp <- toupper(type) == "LP"
  sym <- .mol2_element(type, name)
  bl <- section("BOND")
  bonds <- data.frame(from = integer(), to = integer(), order = integer())
  if (length(bl)) {
    bt <- strsplit(bl, "\\s+")
    code <- tolower(vapply(bt, `[`, "", 4))
    ord <- c("1" = 1L, "2" = 2L, "3" = 3L, ar = 4L, am = 1L, du = 1L, un = 1L)[code]
    bonds <- data.frame(from = match(vapply(bt, function(t) as.integer(t[2]), 0L), ids),
                        to = match(vapply(bt, function(t) as.integer(t[3]), 0L), ids),
                        order = unname(ord))
    bonds <- bonds[!is.na(bonds$order) & !is.na(bonds$from) & !is.na(bonds$to), , drop = FALSE]
  }
  # formal charges
  fc <- integer(length(ids))
  unity <- section("UNITY_ATOM_ATTR")
  if (!is.null(unity)) {
    i <- 1
    while (i <= length(unity)) {
      h <- as.integer(strsplit(unity[i], "\\s+")[[1]][1:2])
      if (anyNA(h)) break
      if (h[2] > 0) for (a in unity[i + seq_len(h[2])]) {
        t <- strsplit(a, "\\s+")[[1]]
        if (tolower(t[1]) == "charge") fc[match(h[1], ids)] <- as.integer(t[2])
      }
      i <- i + 1 + h[2]
    }
  } else {
    fc[toupper(type) == "N.4"] <- 1L
  }
  # carboxylate / phosphate: Kekulé bond orders for the O.co2 oxygens
  co2 <- which(tolower(type) == "o.co2")
  if (length(co2) && nrow(bonds)) {
    k <- which(bonds$from %in% co2 | bonds$to %in% co2)
    o <- ifelse(bonds$from[k] %in% co2, bonds$from[k], bonds$to[k])
    centre <- ifelse(bonds$from[k] %in% co2, bonds$to[k], bonds$from[k])
    for (cen in unique(centre)) {
      kk <- k[centre == cen]
      oo <- o[centre == cen]
      if (is.null(unity)) {
        bonds$order[kk] <- c(2L, rep(1L, length(kk) - 1L))
        fc[oo[-1]] <- -1L
      } else {
        bonds$order[kk] <- ifelse(fc[oo] < 0, 1L, 2L)
      }
    }
  }
  keep <- !lp
  m <- molecule(sym[keep], xyz[keep, 1], xyz[keep, 2], xyz[keep, 3], label = name[keep],
                formal_charge = fc[keep], title = title)
  if (any(lp) && nrow(bonds)) {
    bonds <- bonds[keep[bonds$from] & keep[bonds$to], , drop = FALSE]
    newid <- cumsum(keep)
    bonds$from <- newid[bonds$from]
    bonds$to <- newid[bonds$to]
  }
  rownames(bonds) <- NULL
  attr(m, "bonds") <- .as_bonds(bonds, nrow(m))
  m$atom_type <- type[keep]
  if (charge_type != "NO_CHARGES" && !all(is.na(q))) m$partial_charge <- q[keep]
  attr(m, "properties") <- list(charge_type = charge_type)
  m
}

#' @rdname read_mol2
#' @export
write_mol2 <- function(x, file = NULL, title = NULL, charges = NULL, resname = "MOL") {
  m <- as_molecule(x)
  n <- nrow(m)
  bonds <- .bonds_or_guess(m)
  if (is.null(bonds)) bonds <- data.frame(from = integer(), to = integer(), order = integer())
  if (is.null(title)) title <- attr(m, "title")
  if (is.null(title) || is.na(title) || !nzchar(title)) title <- "*****"
  if (is.null(charges) && !is.null(m$partial_charge)) charges <- m$partial_charge
  if (!is.null(charges) && length(charges) != n) {
    stop("write_mol2: 'charges' must have one value per atom (", n, ").", call. = FALSE)
  }
  typ <- .mol2_types(m, bonds)
  lab <- gsub("\\s+", "_", as.character(m$label))
  if (any(!nzchar(lab)) || anyDuplicated(lab)) lab <- paste0(m$symbol, seq_len(n))
  q <- if (is.null(charges)) rep(0, n) else as.numeric(charges)
  lines <- c("@<TRIPOS>MOLECULE", title,
             sprintf("%d %d 1 0 0", n, nrow(bonds)), "SMALL",
             if (is.null(charges)) "NO_CHARGES" else "USER_CHARGES", "",
             "@<TRIPOS>ATOM",
             sprintf("%7d %-8s %10.4f %10.4f %10.4f %-6s %4d %-6s %9.4f",
                     seq_len(n), lab, m$x, m$y, m$z, typ$atom, 1L, resname, q))
  charged <- which(m$formal_charge != 0)
  if (length(charged)) {
    lines <- c(lines, "@<TRIPOS>UNITY_ATOM_ATTR",
               as.vector(rbind(sprintf("%d 1", charged),
                               sprintf("charge %d", m$formal_charge[charged]))))
  }
  lines <- c(lines, "@<TRIPOS>BOND",
             if (nrow(bonds)) sprintf("%6d %5d %5d %s", seq_len(nrow(bonds)),
                                      bonds$from, bonds$to, typ$bond),
             "@<TRIPOS>SUBSTRUCTURE", sprintf("%6d %-6s %6d GROUP", 1L, resname, 1L))
  .write_or_return(lines, file)
}

# Element from a SYBYL atom type, falling back on the atom name
.mol2_element <- function(type, name) {
  el <- sub("\\..*$", "", type)
  el <- paste0(toupper(substr(el, 1, 1)), tolower(substring(el, 2)))
  bad <- !(el %in% .element_symbols)
  if (any(bad)) {
    nm <- sub("^[0-9]*([A-Za-z]{1,2}).*$", "\\1", name[bad])
    two <- paste0(toupper(substr(nm, 1, 1)), tolower(substr(nm, 2, 2)))
    one <- toupper(substr(nm, 1, 1))
    el[bad] <- ifelse(two %in% .element_symbols, two,
                      ifelse(one %in% .element_symbols, one, "X"))
  }
  el
}

# SYBYL atom types and MOL2 bond types from elements, bond orders and charges
.mol2_types <- function(m, bonds) {
  n <- nrow(m)
  sym <- m$symbol
  fc <- m$formal_charge
  nb <- rep(list(integer()), n)
  od <- rep(list(integer()), n)
  for (k in seq_len(nrow(bonds))) {
    i <- bonds$from[k]
    j <- bonds$to[k]
    nb[[i]] <- c(nb[[i]], j); od[[i]] <- c(od[[i]], bonds$order[k])
    nb[[j]] <- c(nb[[j]], i); od[[j]] <- c(od[[j]], bonds$order[k])
  }
  deg <- lengths(nb)
  carbonyl <- vapply(seq_len(n), function(i)
    sym[i] == "C" && any(sym[nb[[i]]] %in% c("O", "S") & od[[i]] == 2), NA)
  co2 <- logical(n)
  for (i in which(sym %in% c("C", "P"))) {
    t <- nb[[i]][sym[nb[[i]]] == "O" & deg[nb[[i]]] == 1]
    if (length(t) >= 2 && any(fc[t] < 0) && (sym[i] == "P" || length(t) == 2)) co2[t] <- TRUE
  }
  conj <- vapply(seq_len(n), function(i) any(od[[i]] %in% c(2L, 4L)), NA)
  atom <- vapply(seq_len(n), function(i) {
    o <- od[[i]]
    ar <- any(o == 4L)
    dbl <- sum(o == 2L)
    tri <- any(o == 3L)
    switch(sym[i],
      C = if (ar) "C.ar" else if (tri || dbl >= 2) "C.1" else if (dbl == 1) "C.2"
          else if (fc[i] > 0 && deg[i] == 3) "C.cat" else "C.3",
      N = if (ar) "N.ar" else if (tri) "N.1"
          else if (dbl >= 1) (if (fc[i] > 0) "N.pl3" else "N.2")
          else if (fc[i] > 0 && deg[i] == 4) "N.4"
          else if (any(carbonyl[nb[[i]]])) "N.am"
          else if (any(conj[nb[[i]]]) && fc[i] == 0) "N.pl3" else "N.3",
      O = if (co2[i]) "O.co2" else if (dbl >= 1) "O.2" else "O.3",
      S = {
        nO <- sum(sym[nb[[i]]] == "O" & o == 2L)
        if (nO >= 2) "S.O2" else if (nO == 1 && deg[i] >= 3) "S.O"
        else if (dbl >= 1 || ar) "S.2" else "S.3"
      },
      P = "P.3",
      if (isTRUE(m$ghost[i])) "Du" else sym[i])
  }, "")
  bond <- as.character(bonds$order)
  bond[bonds$order == 4L] <- "ar"
  a1 <- atom[bonds$from]
  a2 <- atom[bonds$to]
  amide <- bonds$order == 1L & ((carbonyl[bonds$from] & a2 == "N.am") |
                                  (carbonyl[bonds$to] & a1 == "N.am"))
  bond[amide] <- "am"
  bond[co2[bonds$from] | co2[bonds$to]] <- "ar"
  list(atom = atom, bond = bond)
}
