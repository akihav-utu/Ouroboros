#' Read and write SDF/MOL files
#'
#' `read_sdf()` reads one record of an SDF (or a MOL file) in the V2000 or
#' V3000 format, including bond orders, formal charges (`M  CHG` lines, or the
#' atom block charge codes when there are none) and the data fields
#' (`> <NAME>`), which are kept in the attribute `properties`. This is the
#' format of PubChem's `SDF` output. `write_sdf()` writes a V2000 record;
#' bonds are guessed with [guess_bonds()] when the molecule has none (e.g. a
#' PySCF `Mole`).
#'
#' @param x For `read_sdf()`: a file path or the file contents (one string
#'   or a character vector of lines). For `write_sdf()`: anything
#'   [as_molecule()] accepts.
#' @param record Which record of a multi-record SDF to read (1-based), or
#'   `NULL` for a list of all records (as `read_xyz(frame = NULL)`).
#' @param file `NULL` to return the text, or a file path to write.
#' @param title Title line; defaults to the molecule's `title`.
#' @param version `"V2000"` (the default; coordinates with 4 decimals, at
#'   most 999 atoms) or `"V3000"` (free format: coordinates with `digits`
#'   decimals, so exact symmetry is kept, and no atom limit). Coordination
#'   bonds (bond order 9 in V3000, e.g. CO to a metal) are written as single
#'   bonds in V2000, which has no such type.
#' @param digits Decimals of the coordinates in V3000 records.
#' @param properties Write the data fields: `TRUE` for the molecule's
#'   `properties` attribute (as `read_sdf()` returns it), or a named list.
#'   `FALSE` (the default) writes none.
#' @return `read_sdf()`: an `ouroboros_molecule`, or a list of them for
#'   `record = NULL`. `write_sdf()`: the SDF text (invisibly when `file` is
#'   given). A list of molecules is written as a multi-record SDF.
#' @seealso [read_xyz()], [write_pdb()], [pubchem_sdf()].
#' @examples
#' water <- molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
#'                   c(0.1173, -0.4692, -0.4692), title = "water")
#' sdf <- write_sdf(water)
#' cat(sdf)
#' read_sdf(sdf)
#' attr(water, "properties") <- list(NAME = "water", POINT_GROUP = "C2v")
#' two <- write_sdf(list(water, water), properties = TRUE)
#' lapply(read_sdf(two, record = NULL), attr, "properties")
#' @export
read_sdf <- function(x, record = 1) {
  lines <- .read_text(x)
  ends <- which(lines == "$$$$")
  starts <- c(1, ends + 1)
  stops <- c(ends - 1, length(lines))
  keep <- starts <= stops
  starts <- starts[keep]
  stops <- stops[keep]
  # trailing blank lines after the last $$$$ are not a record
  blank <- vapply(seq_along(starts), function(k) !any(nzchar(trimws(lines[starts[k]:stops[k]]))), NA)
  starts <- starts[!blank]
  stops <- stops[!blank]
  if (is.null(record)) {
    return(lapply(seq_along(starts), function(k) .read_sdf_record(lines[starts[k]:stops[k]])))
  }
  if (record < 1 || record > length(starts)) {
    stop("read_sdf: record ", record, " not found (", length(starts),
         " records).", call. = FALSE)
  }
  .read_sdf_record(lines[starts[record]:stops[record]])
}

.read_sdf_record <- function(rec) {
  if (length(rec) < 4) stop("read_sdf: record too short.", call. = FALSE)
  counts <- rec[4]
  if (grepl("V3000", counts)) return(.read_v3000(rec))
  natm <- as.integer(substr(counts, 1, 3))
  nbond <- as.integer(substr(counts, 4, 6))
  if (is.na(natm) || is.na(nbond) || length(rec) < 4 + natm + nbond) {
    stop("read_sdf: could not read the counts line: \"", counts, "\".",
         call. = FALSE)
  }
  atom_lines <- rec[4 + seq_len(natm)]
  fixed <- nchar(atom_lines) >= 34
  xyz <- cbind(as.numeric(substr(atom_lines, 1, 10)),
               as.numeric(substr(atom_lines, 11, 20)),
               as.numeric(substr(atom_lines, 21, 30)))
  sym <- trimws(substr(atom_lines, 32, 34))
  if (!all(fixed) || anyNA(xyz)) {
    tok <- strsplit(trimws(atom_lines), "\\s+")
    xyz <- t(vapply(tok, function(t) as.numeric(t[1:3]), numeric(3)))
    sym <- vapply(tok, `[`, "", 4)
  }
  chg_code <- suppressWarnings(as.integer(substr(atom_lines, 37, 39)))
  chg_code[is.na(chg_code)] <- 0L
  charge <- c(0L, 3L, 2L, 1L, 0L, -1L, -2L, -3L)[pmin(pmax(chg_code, 0L), 7L) + 1L]
  bond_lines <- rec[4 + natm + seq_len(nbond)]
  bonds <- data.frame(from = as.integer(substr(bond_lines, 1, 3)),
                      to = as.integer(substr(bond_lines, 4, 6)),
                      order = as.integer(substr(bond_lines, 7, 9)))
  rest <- rec[-seq_len(4 + natm + nbond)]
  chg <- grep("^M  CHG", rest, value = TRUE)
  if (length(chg)) {
    charge[] <- 0L
    for (l in chg) {
      tok <- as.integer(strsplit(trimws(substring(l, 7)), "\\s+")[[1]])
      pairs <- matrix(tok[-1], ncol = 2, byrow = TRUE)
      charge[pairs[, 1]] <- pairs[, 2]
    }
  }
  props <- .sdf_props(rest)
  m <- molecule(sym, xyz[, 1], xyz[, 2], xyz[, 3], formal_charge = charge,
                bonds = bonds, title = trimws(rec[1]))
  attr(m, "properties") <- props
  m
}

.read_v3000 <- function(rec) {
  v <- sub("^M  V30 ", "", grep("^M  V30 ", rec, value = TRUE))
  # join continuation lines (ending in "-")
  out <- character()
  buf <- ""
  for (l in v) {
    if (grepl("-$", l)) {
      buf <- paste0(buf, sub("-$", "", l))
    } else {
      out <- c(out, paste0(buf, l))
      buf <- ""
    }
  }
  block <- function(name) {
    i <- which(out == paste("BEGIN", name))
    j <- which(out == paste("END", name))
    if (!length(i) || !length(j)) return(character())
    if (j[1] - i[1] < 2) return(character())
    out[(i[1] + 1):(j[1] - 1)]
  }
  atoms <- block("ATOM")
  if (!length(atoms)) stop("read_sdf: no V3000 atom block.", call. = FALSE)
  tok <- strsplit(trimws(atoms), "\\s+")
  sym <- vapply(tok, `[`, "", 2)
  xyz <- t(vapply(tok, function(t) as.numeric(t[3:5]), numeric(3)))
  chg <- vapply(tok, function(t) {
    k <- grep("^CHG=", t, value = TRUE)
    if (length(k)) as.integer(sub("^CHG=", "", k[1])) else 0L
  }, 0L)
  ids <- vapply(tok, function(t) as.integer(t[1]), 0L)
  bl <- block("BOND")
  bonds <- if (length(bl)) {
    bt <- strsplit(trimws(bl), "\\s+")
    data.frame(from = match(vapply(bt, function(t) as.integer(t[3]), 0L), ids),
               to = match(vapply(bt, function(t) as.integer(t[4]), 0L), ids),
               order = vapply(bt, function(t) as.integer(t[2]), 0L))
  } else data.frame(from = integer(), to = integer(), order = integer())
  m <- molecule(sym, xyz[, 1], xyz[, 2], xyz[, 3], formal_charge = chg,
                bonds = bonds, title = trimws(rec[1]))
  end <- which(rec == "M  END")
  attr(m, "properties") <- if (length(end)) .sdf_props(rec[-seq_len(end[1])]) else list()
  m
}

# Data fields after the connection table: "> <NAME>" then value lines up to
# a blank line
.sdf_props <- function(rest) {
  props <- list()
  i <- grep("^>.*<.+>", rest)
  for (k in i) {
    name <- sub("^>.*<(.+)>.*$", "\\1", rest[k])
    j <- k + 1
    val <- character()
    while (j <= length(rest) && nzchar(rest[j])) {
      val <- c(val, rest[j])
      j <- j + 1
    }
    props[[name]] <- paste(val, collapse = "\n")
  }
  props
}

#' @rdname read_sdf
#' @export
write_sdf <- function(x, file = NULL, title = NULL, properties = FALSE,
                      version = c("V2000", "V3000"), digits = 10) {
  version <- match.arg(version)
  one <- function(m, title) {
    if (version == "V3000") .sdf_lines_v3000(m, title, properties, digits)
    else .sdf_lines(m, title, properties)
  }
  if (is.list(x) && !is.data.frame(x) && !inherits(x, "python.builtin.object")) {
    if (!is.null(title)) title <- rep_len(title, length(x))
    recs <- lapply(seq_along(x), function(k) {
      one(as_molecule(x[[k]]), if (is.null(title)) NULL else title[[k]])
    })
    return(.write_or_return(unlist(recs), file))
  }
  .write_or_return(one(as_molecule(x), title), file)
}

.sdf_lines_v3000 <- function(m, title, properties, digits) {
  bonds <- .bonds_or_guess(m)
  if (is.null(title)) title <- attr(m, "title")
  f <- paste0("%.", as.integer(digits), "f")
  chg <- ifelse(m$formal_charge != 0, sprintf(" CHG=%d", as.integer(m$formal_charge)), "")
  c(if (is.null(title) || is.na(title)) "" else title,
    sprintf("  %-8s%10s3D", "Ouroboro", ""), "",
    "  0  0  0     0  0            999 V3000",
    "M  V30 BEGIN CTAB",
    sprintf("M  V30 COUNTS %d %d 0 0 0", nrow(m), nrow(bonds)),
    "M  V30 BEGIN ATOM",
    sprintf(paste("M  V30 %d %s", f, f, f, "0%s"), seq_len(nrow(m)), m$symbol,
            m$x, m$y, m$z, chg),
    "M  V30 END ATOM",
    if (nrow(bonds)) c("M  V30 BEGIN BOND",
                       sprintf("M  V30 %d %d %d %d", seq_len(nrow(bonds)), bonds$order,
                               bonds$from, bonds$to),
                       "M  V30 END BOND"),
    "M  V30 END CTAB", "M  END", .sdf_fields(m, properties), "$$$$")
}

.sdf_lines <- function(m, title, properties) {
  if (nrow(m) > 999) {
    stop("write_sdf: V2000 holds at most 999 atoms; use version = \"V3000\".", call. = FALSE)
  }
  bonds <- .bonds_or_guess(m)
  # V2000 has no coordination bond (V3000 type 9): written as single bonds
  bonds$order[bonds$order == 9L] <- 1L
  if (is.null(title)) title <- attr(m, "title")
  code <- c("-3" = 7L, "-2" = 6L, "-1" = 5L, "0" = 0L, "1" = 3L, "2" = 2L,
            "3" = 1L)[as.character(m$formal_charge)]
  code[is.na(code)] <- 0L
  lines <- c(if (is.null(title) || is.na(title)) "" else title,
             # header line: program (cols 3-10), date (11-20), "3D" (21-22)
             sprintf("  %-8s%10s3D", "Ouroboro", ""), "",
             sprintf("%3d%3d  0  0  0  0  0  0  0  0999 V2000", nrow(m),
                     nrow(bonds)),
             sprintf("%10.4f%10.4f%10.4f %-3s 0%3d  0  0  0  0  0  0  0  0  0  0",
                     m$x, m$y, m$z, m$symbol, code),
             if (nrow(bonds)) sprintf("%3d%3d%3d  0", bonds$from, bonds$to,
                                      bonds$order))
  charged <- which(m$formal_charge != 0)
  for (g in split(charged, (seq_along(charged) - 1) %/% 8)) {
    lines <- c(lines, paste0(sprintf("M  CHG%3d", length(g)),
                             paste(sprintf("%4d%4d", g, m$formal_charge[g]),
                                   collapse = "")))
  }
  c(lines, "M  END", .sdf_fields(m, properties), "$$$$")
}

# Data fields: a header line "> <NAME>", the value (one or more lines) and a
# blank line
.sdf_fields <- function(m, properties) {
  if (isTRUE(properties)) properties <- attr(m, "properties")
  if (isFALSE(properties) || !length(properties)) return(character())
  if (is.null(names(properties)) || any(!nzchar(names(properties)))) {
    stop("write_sdf: properties must be a named list.", call. = FALSE)
  }
  unlist(Map(function(name, value) {
    value <- paste(as.character(unlist(value)), collapse = "\n")
    value <- strsplit(value, "\n", fixed = TRUE)[[1]]
    value <- value[nzchar(value)]
    c(sprintf(">  <%s>", name), value, "")
  }, names(properties), properties), use.names = FALSE)
}

#' Read and write XYZ files
#'
#' XYZ files hold one or more frames: the number of atoms, a comment line,
#' then one line per atom with the element symbol (or atomic number) and
#' x, y, z in Angstrom. NGL has no XYZ reader, so XYZ input is shown by
#' converting it to SDF (see [NGLVieweR_mole()]).
#'
#' @param x For `read_xyz()`: a file path or the file contents. For
#'   `write_xyz()`: anything [as_molecule()] accepts, or a list of molecules
#'   (written as frames).
#' @param frame Frame to read (1-based), or `NULL` for a list of all frames.
#' @param file `NULL` to return the text, or a file path to write.
#' @param comment Comment line; defaults to the molecule's `title`.
#' @return `read_xyz()`: an `ouroboros_molecule` (the comment line is its
#'   `title`), or a list of them. `write_xyz()`: the text (invisibly when
#'   `file` is given).
#' @examples
#' xyz <- "3\nwater\nO 0 0 0.1173\nH 0 0.7572 -0.4692\nH 0 -0.7572 -0.4692"
#' read_xyz(xyz)
#' cat(write_xyz(read_xyz(xyz)))
#' @export
read_xyz <- function(x, frame = 1) {
  lines <- .read_text(x)
  frames <- list()
  i <- 1
  while (i <= length(lines)) {
    if (!nzchar(trimws(lines[i]))) {
      i <- i + 1
      next
    }
    n <- suppressWarnings(as.integer(trimws(lines[i])))
    if (is.na(n) || i + 1 + n > length(lines)) {
      stop("read_xyz: bad atom count on line ", i, ": \"", lines[i], "\".",
           call. = FALSE)
    }
    tok <- strsplit(trimws(lines[i + 1 + seq_len(n)]), "\\s+")
    sym <- vapply(tok, `[`, "", 1)
    if (all(grepl("^[0-9]+$", sym))) sym <- .element_symbols[as.integer(sym)]
    xyz <- t(vapply(tok, function(t) as.numeric(t[2:4]), numeric(3)))
    frames[[length(frames) + 1]] <-
      molecule(sym, xyz[, 1], xyz[, 2], xyz[, 3], title = trimws(lines[i + 1]))
    i <- i + 2 + n
  }
  if (is.null(frame)) return(frames)
  if (frame < 1 || frame > length(frames)) {
    stop("read_xyz: frame ", frame, " not found (", length(frames),
         " frames).", call. = FALSE)
  }
  frames[[frame]]
}

#' @rdname read_xyz
#' @export
write_xyz <- function(x, file = NULL, comment = NULL) {
  mols <- if (is.list(x) && !is.data.frame(x)) x else list(x)
  lines <- unlist(lapply(mols, function(m) {
    m <- as_molecule(m)
    cm <- if (is.null(comment)) attr(m, "title") else comment
    c(as.character(nrow(m)), if (is.null(cm) || is.na(cm)) "" else cm,
      sprintf("%-3s %14.8f %14.8f %14.8f", m$symbol, m$x, m$y, m$z))
  }))
  .write_or_return(lines, file)
}

#' Read and write PDB files
#'
#' `write_pdb()` writes the atoms as `HETATM` records with `CONECT` bonds
#' (guessed when the molecule has none); double and triple bonds are written
#' by repeating the partner in the `CONECT` record, which NGL and
#' `read_pdb()` read as the bond order. With `residue_per_atom = TRUE` each
#' atom is its own residue (residue number = atom number), so that
#' per-residue NGLVieweR functions such as [NGLVieweR::colorByValue()] act on
#' single atoms. A molecule with a `molecule` column (crystals from
#' [read_cif()]) gets one residue per molecule. A molecule with a unit cell
#' (attribute `cell`, see [read_cif()]) gets a `CRYST1` record, with space
#' group P 1 when the symmetry has been expanded, so NGL can draw the cell.
#' A `bfactor` column is written to the B-factor field (e.g. values for
#' NGL's `"bfactor"` colour scheme).
#' `read_pdb()` reads `ATOM`/`HETATM` records and `CONECT` bonds of the first
#' model.
#'
#' @param x For `read_pdb()`: a file path or file contents. For
#'   `write_pdb()`: anything [as_molecule()] accepts, or a list of molecules
#'   with the same atoms, written as models (`MODEL`/`ENDMDL`), e.g. a
#'   trajectory.
#' @param file `NULL` to return the text, or a file path to write.
#' @param resname Residue name (3 characters).
#' @param residue_per_atom Put every atom in its own residue.
#' @return `read_pdb()`: an `ouroboros_molecule`. `write_pdb()`: the text
#'   (invisibly when `file` is given).
#' @export
write_pdb <- function(x, file = NULL, resname = "MOL", residue_per_atom = FALSE) {
  frames <- if (is.list(x) && !is.data.frame(x)) lapply(x, as_molecule) else list(as_molecule(x))
  m <- frames[[1]]
  n <- nrow(m)
  if (n > 99999) stop("write_pdb: too many atoms.", call. = FALSE)
  if (any(vapply(frames, nrow, 0L) != n)) {
    stop("write_pdb: all models must have the same number of atoms.", call. = FALSE)
  }
  bonds <- .bonds_or_guess(m)
  idx <- seq_len(n)
  name <- ifelse(nchar(m$symbol) == 1, paste0(" ", m$symbol, idx),
                 paste0(m$symbol, idx))
  name <- substr(sprintf("%-4s", name), 1, 4)
  resno <- if (residue_per_atom) idx else if (!is.null(m$molecule)) as.integer(m$molecule) else
    rep(1L, n)
  bfac <- if (!is.null(m$bfactor)) as.numeric(m$bfactor) else 0
  atom_lines <- function(f) {
    sprintf("HETATM%5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s",
            idx, name, substr(resname, 1, 3), "A", resno %% 10000L,
            f$x, f$y, f$z, 1, bfac, toupper(m$symbol))
  }
  lines <- character()
  title <- attr(m, "title")
  if (!is.null(title) && nzchar(title)) {
    lines <- sprintf("COMPND    %s", substr(title, 1, 70))
  }
  if (!is.null(attr(m, "cell"))) lines <- c(lines, .cryst1_record(attr(m, "cell")))  # R/crystal.R
  if (length(frames) == 1) {
    lines <- c(lines, atom_lines(m))
  } else {
    for (k in seq_along(frames)) {
      lines <- c(lines, sprintf("MODEL     %4d", k), atom_lines(frames[[k]]), "ENDMDL")
    }
  }
  if (nrow(bonds)) {
    # a partner repeated within one CONECT record marks a double (triple) bond;
    # aromatic bonds (order 4) are written once
    rep_n <- ifelse(bonds$order %in% 2:3, bonds$order, 1L)
    nb <- split(rep(c(bonds$to, bonds$from), rep(rep_n, 2)),
                rep(c(bonds$from, bonds$to), rep(rep_n, 2)))
    for (a in names(nb)) {
      partners <- sort(nb[[a]])
      runs <- split(partners, partners)[as.character(unique(partners))]
      line <- integer()
      for (r in runs) {
        if (length(line) + length(r) > 4) {
          lines <- c(lines, paste0(sprintf("CONECT%5d", as.integer(a)),
                                   paste(sprintf("%5d", line), collapse = "")))
          line <- integer()
        }
        line <- c(line, r)
      }
      lines <- c(lines, paste0(sprintf("CONECT%5d", as.integer(a)),
                               paste(sprintf("%5d", line), collapse = "")))
    }
  }
  .write_or_return(c(lines, "END"), file)
}

#' @rdname write_pdb
#' @export
read_pdb <- function(x) {
  lines <- .read_text(x)
  endmdl <- grep("^ENDMDL", lines)
  if (length(endmdl)) lines <- lines[seq_len(endmdl[1])]
  at <- grep("^(ATOM  |HETATM)", lines, value = TRUE)
  if (!length(at)) stop("read_pdb: no ATOM/HETATM records.", call. = FALSE)
  serial <- as.integer(substr(at, 7, 11))
  name <- trimws(substr(at, 13, 16))
  elem <- trimws(substr(at, 77, 78))
  guess <- sub("^[0-9]*([A-Za-z]{1,2}).*$", "\\1", name)
  guess <- ifelse(nchar(guess) == 2 & !(.normalise_symbol(guess) %in% .element_symbols),
                  substr(guess, 1, 1), guess)
  elem[!nzchar(elem)] <- guess[!nzchar(elem)]
  m <- molecule(elem, as.numeric(substr(at, 31, 38)),
                as.numeric(substr(at, 39, 46)), as.numeric(substr(at, 47, 54)),
                label = name)
  con <- grep("^CONECT", lines, value = TRUE)
  if (length(con)) {
    pairs <- do.call(rbind, lapply(con, function(l) {
      f <- suppressWarnings(as.integer(substring(l, seq(7, nchar(l), 5),
                                                 pmin(seq(11, nchar(l) + 4, 5), nchar(l)))))
      f <- f[!is.na(f)]
      if (length(f) < 2) return(NULL)
      tab <- table(f[-1])                  # repeated partner = bond order
      cbind(f[1], as.integer(names(tab)), as.integer(tab))
    }))
    if (!is.null(pairs)) {
      ord <- pmin(pairs[, 3], 3L)
      pairs <- cbind(match(pairs[, 1], serial), match(pairs[, 2], serial))
      ok <- stats::complete.cases(pairs)
      pairs <- t(apply(pairs[ok, , drop = FALSE], 1, sort))
      ord <- ord[ok]
      key <- paste(pairs[, 1], pairs[, 2])
      o <- tapply(ord, key, max)
      first <- !duplicated(key)
      attr(m, "bonds") <- .as_bonds(cbind(pairs[first, , drop = FALSE],
                                          as.integer(o[key[first]])), nrow(m))
    }
  }
  title <- grep("^(COMPND|HEADER)", lines, value = TRUE)
  if (length(title)) attr(m, "title") <- trimws(substring(title[1], 11))
  m
}

#' Read and write Gaussian cube files
#'
#' Cube files hold values on a 3-D grid (orbitals, densities, potentials)
#' and the atoms. They are written by PySCF's `pyscf.tools.cubegen` (see
#' [cubegen_orbital()]) and by most other quantum chemistry programs.
#' `read_cube()` returns the grid in Bohr, as in the file (cubes in
#' Angstrom, flagged by negative grid counts, are converted), and the atoms
#' as an `ouroboros_molecule` in Angstrom. Cubes with several orbitals
#' (negative atom count) give a 4-D `data` array.
#'
#' Cubes on the same grid can be combined with arithmetic, e.g.
#' `cube_ab - cube_a - cube_b` for a difference density.
#'
#' @param x For `read_cube()`: a file path or the file contents. For
#'   `write_cube()`: an `ouroboros_cube`.
#' @param file `NULL` to return the text, or a file path to write.
#' @param digits Significant digits of the values (5 as in PySCF; fewer
#'   gives smaller files for the viewer).
#' @return `read_cube()`: an `ouroboros_cube`, a list with `comment`,
#'   `origin` (Bohr), `axes` (3 x 3, rows are the voxel vectors in Bohr), `n`
#'   (grid points per axis), `data` (array `[n1, n2, n3]` or
#'   `[n1, n2, n3, k]`), `values` (orbital numbers for multi-orbital cubes)
#'   and `molecule`. `write_cube()`: the text (invisibly when `file` is
#'   given).
#' @export
read_cube <- function(x) {
  lines <- .read_text(x)
  num <- function(l) as.numeric(strsplit(trimws(l), "\\s+")[[1]])
  h <- num(lines[3])
  natm <- as.integer(h[1])
  origin <- h[2:4]
  ax <- t(vapply(lines[4:6], num, numeric(4), USE.NAMES = FALSE))
  n <- as.integer(ax[, 1])
  axes <- ax[, 2:4]
  if (any(n < 0)) {
    n <- abs(n)
    axes <- axes / .BOHR
    origin <- origin / .BOHR
  }
  at <- t(vapply(lines[6 + seq_len(abs(natm))], num, numeric(5), USE.NAMES = FALSE))
  pos <- 7 + abs(natm)
  values <- NULL
  if (natm < 0) {
    v <- num(lines[pos])
    values <- v[-1][seq_len(v[1])]
    pos <- pos + 1
  }
  k <- if (is.null(values)) 1L else length(values)
  vals <- scan(text = lines[pos:length(lines)], quiet = TRUE)
  if (length(vals) != prod(n) * k) {
    stop("read_cube: expected ", prod(n) * k, " values, found ", length(vals),
         ".", call. = FALSE)
  }
  data <- if (k == 1) {
    aperm(array(vals, c(n[3], n[2], n[1])), c(3, 2, 1))
  } else {
    aperm(array(vals, c(k, n[3], n[2], n[1])), c(4, 3, 2, 1))
  }
  z <- as.integer(at[, 1])
  sym <- ifelse(z >= 1 & z <= length(.element_symbols),
                .element_symbols[pmax(z, 1L)], "X")
  mol <- molecule(sym, at[, 3] * .BOHR, at[, 4] * .BOHR, at[, 5] * .BOHR,
                  title = trimws(lines[1]))
  structure(list(comment = lines[1:2], origin = origin, axes = axes, n = n,
                 data = data, values = values, atomic_number = z,
                 nuclear_charge = at[, 2], molecule = mol),
            class = "ouroboros_cube")
}

#' @rdname read_cube
#' @export
write_cube <- function(x, file = NULL, digits = 5) {
  if (!inherits(x, "ouroboros_cube")) {
    stop("write_cube: 'x' must be an ouroboros_cube (see read_cube()).",
         call. = FALSE)
  }
  if (length(dim(x$data)) != 3) {
    stop("write_cube: only single-value cubes can be written.", call. = FALSE)
  }
  m <- x$molecule
  b <- 1 / .BOHR
  head <- c(x$comment[1:2],
            sprintf("%5d%12.6f%12.6f%12.6f", nrow(m), x$origin[1], x$origin[2],
                    x$origin[3]),
            sprintf("%5d%12.6f%12.6f%12.6f", x$n, x$axes[, 1], x$axes[, 2],
                    x$axes[, 3]),
            sprintf("%5d%12.6f%12.6f%12.6f%12.6f", x$atomic_number,
                    x$nuclear_charge, m$x * b, m$y * b, m$z * b))
  nz <- x$n[3]
  vals <- sprintf(paste0("%", digits + 8, ".", digits - 1, "E"),
                  as.vector(aperm(x$data, c(3, 2, 1))))
  per_run <- ceiling(nz / 6)
  run <- rep(seq_len(prod(x$n[1:2])), each = nz)
  line_id <- (run - 1) * per_run + rep((seq_len(nz) - 1) %/% 6, prod(x$n[1:2]))
  body <- vapply(split(vals, line_id), paste, "", collapse = "")
  .write_or_return(c(head, body), file)
}

#' @export
print.ouroboros_cube <- function(x, ...) {
  r <- range(x$data)
  cat("<ouroboros_cube> ", paste(x$n, collapse = " x "), " grid, ",
      nrow(x$molecule), " atoms, ",
      if (!is.null(x$values)) paste0(length(x$values), " orbitals, ") else "",
      "values ", format(r[1], digits = 4), " to ", format(r[2], digits = 4),
      "\n  ", trimws(x$comment[1]), "\n", sep = "")
  invisible(x)
}

#' @export
Ops.ouroboros_cube <- function(e1, e2) {
  get <- function(e) if (inherits(e, "ouroboros_cube")) e$data else e
  ref <- if (inherits(e1, "ouroboros_cube")) e1 else e2
  if (inherits(e1, "ouroboros_cube") && !missing(e2) &&
      inherits(e2, "ouroboros_cube")) {
    if (!identical(e1$n, e2$n) || max(abs(e1$origin - e2$origin)) > 1e-4 ||
        max(abs(e1$axes - e2$axes)) > 1e-6) {
      stop("cube arithmetic needs cubes on the same grid.", call. = FALSE)
    }
  }
  args <- if (missing(e2)) list(get(e1)) else list(get(e1), get(e2))
  ref$data <- do.call(.Generic, args)
  ref$comment[1] <- paste("Ouroboros: cube arithmetic", .Generic)
  ref
}

# Cube contents as one string: file path, text or ouroboros_cube.
.cube_text <- function(cube, digits = 5) {
  if (inherits(cube, "ouroboros_cube")) return(write_cube(cube, digits = digits))
  paste(.read_text(cube), collapse = "\n")
}

# Atoms of a molden file ([Atoms] AU or Angs): name number Z x y z
.read_molden_atoms <- function(lines) {
  i <- grep("^\\s*\\[Atoms\\]", lines, ignore.case = TRUE)
  if (!length(i)) stop("no [Atoms] section in the molden file.", call. = FALSE)
  bohr <- grepl("AU", lines[i[1]], ignore.case = TRUE)
  j <- i[1] + 1
  rows <- character()
  while (j <= length(lines) && !grepl("^\\s*\\[", lines[j])) {
    if (nzchar(trimws(lines[j]))) rows <- c(rows, lines[j])
    j <- j + 1
  }
  tok <- strsplit(trimws(rows), "\\s+")
  z <- vapply(tok, function(t) as.integer(t[3]), 0L)
  xyz <- t(vapply(tok, function(t) as.numeric(t[4:6]), numeric(3)))
  if (bohr) xyz <- xyz * .BOHR
  ghost <- z < 1
  sym <- ifelse(ghost, sub("^([A-Za-z]{1,2}).*$", "\\1", vapply(tok, `[`, "", 1)),
                .element_symbols[pmax(z, 1L)])
  t1 <- grep("^\\s*\\[Title\\]", lines, ignore.case = TRUE)
  title <- if (length(t1) && t1[1] < length(lines) && !grepl("^\\s*\\[", lines[t1[1] + 1])) trimws(lines[t1[1] + 1]) else ""
  molecule(sym, xyz[, 1], xyz[, 2], xyz[, 3], ghost = ghost, title = title)
}
