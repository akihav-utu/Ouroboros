#' Molecules
#'
#' Ouroboros keeps a molecule as a data frame of atoms, one row per atom,
#' with the columns `symbol` (element symbol), `x`, `y`, `z` (Angstrom),
#' `label` (atom label, e.g. PySCF's `atom_symbol()`, which may be `"H1"` or
#' `"X-H"`), `formal_charge` and `ghost` (ghost atoms: basis functions
#' without a nucleus, written `"X-H"` or `"ghost-H"` in PySCF). The attributes `bonds` (a data frame with
#' the columns `from`, `to`, `order`; atoms are numbered by row, i.e.
#' 1-based) and `title` complete it. The class is `ouroboros_molecule`.
#'
#' `molecule()` builds one from vectors; [as_molecule()] converts other
#' objects.
#'
#' @param symbol Element symbols (case-insensitive; normalised to e.g. `"Cl"`)
#'   or atomic numbers. PySCF ghost labels (`"X-H"`, `"ghost-H"`) give the
#'   element with `ghost = TRUE`.
#' @param x,y,z Cartesian coordinates in Angstrom.
#' @param label Atom labels; defaults to `symbol`.
#' @param formal_charge Formal charges of the atoms (integers).
#' @param ghost Ghost atoms (logical); also set from ghost labels in `symbol`.
#' @param bonds `NULL` or a data frame (or two- or three-column matrix) of
#'   `from`, `to` and `order` (1 single, 2 double, 3 triple, 4 aromatic).
#' @param title Title (first line of SDF, comment line of XYZ).
#'
#' @return An `ouroboros_molecule`.
#' @seealso [guess_bonds()], [as_atom()], [write_sdf()], [NGLVieweR_mole()].
#' @examples
#' water <- molecule(c("O", "H", "H"),
#'                   x = c(0, 0, 0), y = c(0, 0.7572, -0.7572),
#'                   z = c(0.1173, -0.4692, -0.4692), title = "water")
#' water
#' as_atom(water)
#' @export
molecule <- function(symbol, x, y, z, label = symbol, formal_charge = 0L,
                     ghost = FALSE, bonds = NULL, title = "") {
  is_ghost <- if (is.character(symbol)) .is_ghost_label(symbol) else FALSE
  if (is.character(symbol)) symbol <- sub(.ghost_pattern, "\\2", trimws(symbol),
                                          ignore.case = TRUE)
  symbol <- .normalise_symbol(symbol)
  n <- length(symbol)
  atoms <- data.frame(symbol = symbol,
                      x = as.numeric(x), y = as.numeric(y), z = as.numeric(z),
                      label = rep_len(as.character(label), n),
                      formal_charge = rep_len(as.integer(formal_charge), n),
                      ghost = rep_len(as.logical(ghost), n) | rep_len(is_ghost, n),
                      stringsAsFactors = FALSE)
  if (anyNA(atoms[c("x", "y", "z")])) {
    stop("molecule: coordinates must not be NA.", call. = FALSE)
  }
  attr(atoms, "bonds") <- .as_bonds(bonds, n)
  attr(atoms, "title") <- as.character(title)[1]
  class(atoms) <- c("ouroboros_molecule", "data.frame")
  atoms
}

#' Convert objects to molecules
#'
#' Methods exist for: `ouroboros_molecule` (returned as is); data frames with
#' the columns `symbol` (or `element`), `x`, `y`, `z` and optionally `label`,
#' `formal_charge`; character file paths or file contents in SDF/MOL, MOL2,
#' XYZ, PDB or CIF format (small-molecule CIF with [read_cif()], mmCIF with
#' [read_structure()]), cube or molden files (format from `format`, the file
#' extension, or the contents), and InChI strings (built with
#' [inchi_molecule()], needs RDKit);
#' `ouroboros_cube` (the atoms in the cube file); and PySCF `Mole`, `Cell`
#' and SCF objects created with 'RPySCF' (coordinates from
#' `mol$atom_coords(unit = "Angstrom")`, symbols from `atom_pure_symbol()`,
#' labels from `atom_symbol()`; no bonds, see [guess_bonds()]).
#'
#' @param x Object to convert.
#' @param format For character input: `"sdf"`, `"mol"`, `"mol2"`, `"xyz"`,
#'   `"pdb"`, `"cif"`, `"cube"`, `"molden"` or `"inchi"`.
#' @param ... Passed to the reader for character input (e.g. `record`).
#' @return An `ouroboros_molecule` (see [molecule()]).
#' @export
as_molecule <- function(x, ...) UseMethod("as_molecule")

#' @export
as_molecule.ouroboros_molecule <- function(x, ...) x

#' @export
as_molecule.data.frame <- function(x, ...) {
  x_obj <- x
  names(x_obj) <- tolower(names(x_obj))
  if ("element" %in% names(x_obj) && !"symbol" %in% names(x_obj)) {
    x_obj$symbol <- x_obj$element
  }
  need <- c("symbol", "x", "y", "z")
  if (!all(need %in% names(x_obj))) {
    stop("as_molecule: a data frame needs the columns symbol, x, y and z.",
         call. = FALSE)
  }
  molecule(x_obj$symbol, x_obj$x, x_obj$y, x_obj$z,
           label = if (is.null(x_obj$label)) x_obj$symbol else x_obj$label,
           formal_charge = if (is.null(x_obj$formal_charge)) 0L else x_obj$formal_charge,
           ghost = if (is.null(x_obj$ghost)) FALSE else x_obj$ghost,
           bonds = attr(x_obj, "bonds"),
           title = if (is.null(attr(x_obj, "title"))) "" else attr(x_obj, "title"))
}

#' @export
#' @rdname as_molecule
as_molecule.character <- function(x, format = NULL, ...) {
  text <- .read_text(x)
  if (is.null(format)) {
    format <- if (.is_file(x)) .file_ext(x) else .guess_format(text)
    if (!nzchar(format)) format <- .guess_format(text)
  }
  switch(tolower(format),
         sdf = , sd = , mol = read_sdf(text, ...),
         mol2 = read_mol2(text, ...),
         cif = , mmcif = if (any(grepl("^_atom_site\\.", text))) as_molecule(read_structure(text))
                         else read_cif(text, ...),
         inchi = inchi_molecule(paste(text, collapse = ""), ...),
         xyz = read_xyz(text, ...),
         pdb = , ent = read_pdb(text, ...),
         cube = , cub = read_cube(text)$molecule,
         molden = , molf = .read_molden_atoms(text),
         stop("as_molecule: unsupported format \"", format,
              "\"; use sdf, mol, mol2, xyz, pdb, cif, cube, molden or inchi.", call. = FALSE))
}

#' @export
as_molecule.ouroboros_cube <- function(x, ...) x$molecule

#' @export
print.ouroboros_molecule <- function(x, ...) {
  title <- attr(x, "title")
  bonds <- attr(x, "bonds")
  cat("<ouroboros_molecule> ", if (nzchar(title)) paste0(title, ": ") else "",
      .hill_formula(x$symbol),
      ", ", nrow(x), " atoms, ",
      if (is.null(bonds)) "no bonds" else paste(nrow(bonds), "bonds"), "\n",
      sep = "")
  df <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  attr(df, "bonds") <- NULL
  attr(df, "title") <- NULL
  print(utils::head(df, 20), row.names = FALSE)
  if (nrow(x) > 20) cat("... (", nrow(x) - 20, " more atoms)\n", sep = "")
  invisible(x)
}

#' Guess bonds from interatomic distances
#'
#' Two atoms are bonded when their distance is below `tolerance` times the
#' sum of their covalent radii (PySCF's `pyscf.data.radii.COVALENT`, from
#' Cordero et al. 2008). All guessed bonds have order 1. PySCF molecules
#' carry no bonds, so this is used when a `Mole` is drawn.
#'
#' @param x Anything [as_molecule()] accepts.
#' @param tolerance Scale factor for the sum of covalent radii.
#' @return The molecule with its `bonds` attribute replaced.
#' @references B. Cordero, V. Gomez, A. E. Platero-Prats, M. Reves,
#'   J. Echeverria, E. Cremades, F. Barragan and S. Alvarez, Covalent radii
#'   revisited, Dalton Trans. 2008, 2832. \doi{10.1039/b801115j}
#' @examples
#' water <- molecule(c("O", "H", "H"), c(0, 0, 0), c(0, 0.7572, -0.7572),
#'                   c(0.1173, -0.4692, -0.4692))
#' attr(guess_bonds(water), "bonds")
#' @export
guess_bonds <- function(x, tolerance = 1.2) {
  m <- as_molecule(x)
  n <- nrow(m)
  attr(m, "bonds") <- NULL
  if (n < 2) {
    attr(m, "bonds") <- data.frame(from = integer(), to = integer(),
                                   order = integer())
    return(m)
  }
  r <- unname(.covalent_radius[m$symbol])
  r[is.na(r)] <- 1.5
  xyz <- as.matrix(m[c("x", "y", "z")])
  d <- as.matrix(stats::dist(xyz))
  lim <- tolerance * outer(r, r, "+")
  hit <- which(upper.tri(d) & d > 0.1 & d < lim, arr.ind = TRUE)
  hit <- hit[order(hit[, 1], hit[, 2]), , drop = FALSE]
  attr(m, "bonds") <- .as_bonds(data.frame(from = hit[, 1], to = hit[, 2],
                                           order = rep(1L, nrow(hit))), n)
  m
}

#' PySCF `atom` input from a molecule
#'
#' Formats a molecule as the `atom` string of PySCF's `gto.M()` /
#' 'RPySCF' `gto_M()`: `"O 0.000000 0.000000 0.117300; H ..."`, in Angstrom
#' (PySCF's default `unit`).
#'
#' @param x Anything [as_molecule()] accepts.
#' @param digits Decimal places of the coordinates.
#' @param use_label Write `label` instead of `symbol` (ghost atoms are
#'   written `"X-H"` either way).
#' @return A character string.
#' @export
as_atom <- function(x, digits = 6, use_label = FALSE) {
  m <- as_molecule(x)
  sym <- if (use_label) m$label else m$symbol
  sym <- ifelse(m$ghost & !.is_ghost_label(sym), paste0("X-", m$symbol), sym)
  fmt <- paste0("%s %.", digits, "f %.", digits, "f %.", digits, "f")
  paste(sprintf(fmt, sym, m$x, m$y, m$z), collapse = "; ")
}

# ---- internal helpers -------------------------------------------------------

# Hill order: C, then H, then the rest alphabetically (alphabetical if no C).
.hill_formula <- function(symbol) {
  n <- table(symbol)
  el <- sort(names(n))
  if ("C" %in% el) el <- c("C", if ("H" %in% el) "H", setdiff(el, c("C", "H")))
  paste0(el, ifelse(n[el] > 1, n[el], ""), collapse = "")
}

.normalise_symbol <- function(symbol) {
  if (is.numeric(symbol)) {
    z <- as.integer(symbol)
    if (any(is.na(z) | z < 1 | z > length(.element_symbols))) {
      stop("molecule: atomic numbers must be 1-", length(.element_symbols),
           ".", call. = FALSE)
    }
    return(.element_symbols[z])
  }
  s <- sub("^([A-Za-z]{1,2}).*$", "\\1", trimws(as.character(symbol)))
  s <- paste0(toupper(substr(s, 1, 1)), tolower(substr(s, 2, nchar(s))))
  two <- nchar(s) == 2 & !(s %in% .element_symbols)
  s[two] <- substr(s[two], 1, 1)
  bad <- !(s %in% c(.element_symbols, "X"))
  if (any(bad)) {
    stop("molecule: unknown element symbol(s): ",
         paste(unique(symbol[bad]), collapse = ", "), call. = FALSE)
  }
  s
}

.ghost_pattern <- "^(X|GHOST)[-_:]([A-Za-z]{1,2}).*$"
.is_ghost_label <- function(s) grepl(.ghost_pattern, trimws(s), ignore.case = TRUE)

.as_bonds <- function(bonds, n) {
  empty <- data.frame(from = integer(), to = integer(), order = integer())
  if (is.null(bonds)) return(NULL)
  if (is.matrix(bonds)) bonds <- as.data.frame(bonds)
  if (!is.data.frame(bonds) || ncol(bonds) < 2) {
    stop("bonds must be a data frame or matrix with columns from, to [, order].",
         call. = FALSE)
  }
  if (nrow(bonds) == 0) return(empty)
  out <- data.frame(from = as.integer(bonds[[1]]), to = as.integer(bonds[[2]]),
                    order = if (ncol(bonds) >= 3) as.integer(bonds[[3]]) else 1L)
  if (any(is.na(out$from) | is.na(out$to) | out$from < 1 | out$to < 1 |
          out$from > n | out$to > n)) {
    stop("bonds refer to atoms outside 1..", n, ".", call. = FALSE)
  }
  out
}

.bonds_or_guess <- function(m) {
  if (is.null(attr(m, "bonds"))) m <- guess_bonds(m)
  attr(m, "bonds")
}

.is_file <- function(x) {
  is.character(x) && length(x) == 1 && !is.na(x) && nchar(x) < 4096 &&
    !grepl("[\r\n]", x) && file.exists(x) && !dir.exists(x)
}

.read_text <- function(x) {
  if (!is.character(x) || length(x) == 0) {
    stop("expected a file path or file contents as text.", call. = FALSE)
  }
  if (.is_file(x)) return(readLines(x, warn = FALSE))
  if (length(x) == 1 && !grepl("[\r\n]", x) && grepl("\\.[[:alnum:]]{1,5}$", x)) {
    stop("file not found: ", x, call. = FALSE)
  }
  unlist(strsplit(paste(x, collapse = "\n"), "\r?\n"))
}

.file_ext <- function(path) {
  ext <- tolower(sub(".*\\.([[:alnum:]]+)$", "\\1", basename(path)))
  if (identical(ext, tolower(basename(path)))) "" else ext
}

.guess_format <- function(lines) {
  if (length(lines) >= 1 && grepl("^\\s*InChI=", lines[1])) return("inchi")
  if (any(grepl("^@<TRIPOS>", lines))) return("mol2")
  if (any(grepl("^data_", lines)) && any(grepl("^_(atom_site|cell)", lines))) return("cif")
  if (any(grepl("V2000|V3000|^M  END", lines))) return("sdf")
  if (any(grepl("^(ATOM  |HETATM)", lines))) return("pdb")
  if (any(grepl("^\\s*\\[Molden Format\\]", lines, ignore.case = TRUE))) return("molden")
  if (length(lines) >= 1 && grepl("^\\s*[0-9]+\\s*$", lines[1])) return("xyz")
  stop("could not tell the format of the text; give 'format'.", call. = FALSE)
}

.write_or_return <- function(lines, file) {
  text <- paste0(paste(lines, collapse = "\n"), "\n")
  if (is.null(file)) return(text)
  writeLines(lines, file)
  invisible(text)
}
