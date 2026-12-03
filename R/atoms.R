#' Atoms of a protein structure
#'
#' `structure_atoms()` reads the atom records of a structure (PDB or mmCIF)
#' into a data frame with the PDB names: `record` (`"ATOM"`, `"HETATM"`),
#' `serial`, `atom` (atom name), `altloc`, `resname`, `chain`, `resno`,
#' `icode`, `x`, `y`, `z` (Angstrom), `occupancy`, `b` (B-factor; pLDDT for
#' AlphaFold models), `element` and `model`. For mmCIF the author fields
#' (`auth_asym_id`, `auth_seq_id`, ...) are used, as in PDB files.
#'
#' @param x An `ouroboros_structure` ([rcsb_structure()],
#'   [uniprot_structure()], [read_structure()]), or a file path or text.
#' @param altloc Alternate locations: `"first"` keeps, per residue, the atoms
#'   without an alternate location and those of the first one (usually
#'   `"A"`); a letter keeps that one; `"all"` keeps all.
#' @param hydrogens Keep hydrogen (and deuterium) atoms.
#' @param model Model number to keep (NMR ensembles, trajectories), or
#'   `NULL` for all.
#' @return A data frame, one row per atom.
#' @examples
#' pdb <- c(
#'   "ATOM      1  N   GLY A   1      -0.966   0.493   1.500  1.00 10.00           N",
#'   "ATOM      2  CA  GLY A   1       0.257   0.418   0.692  1.00 10.00           C",
#'   "ATOM      3  C   GLY A   1      -0.094   0.017  -0.716  1.00 10.00           C",
#'   "ATOM      4  O   GLY A   1      -1.056  -0.682  -0.923  1.00 10.00           O")
#' structure_atoms(paste(pdb, collapse = "\n"))
#' @export
structure_atoms <- function(x, altloc = "first", hydrogens = TRUE, model = 1) {
  if (!inherits(x, "ouroboros_structure")) x <- read_structure(x)
  a <- if (x$format == "cif") .cif_atoms(x$data) else .pdb_atoms(x$data)
  if (!nrow(a)) stop("structure_atoms: no atom records.", call. = FALSE)
  if (!is.null(model)) {
    a <- a[a$model == if (model == 1 && !any(a$model == 1)) min(a$model) else model, ,
           drop = FALSE]
  }
  if (!hydrogens) a <- a[!a$element %in% c("H", "D"), , drop = FALSE]
  if (!identical(altloc, "all")) {
    has <- nzchar(a$altloc)
    if (identical(altloc, "first")) {
      key <- paste(a$model, a$chain, a$resno, a$icode, sep = "|")
      first <- tapply(a$altloc[has], key[has], function(v) sort(v)[1])
      keep <- !has | a$altloc == first[key]
      keep[is.na(keep)] <- FALSE
    } else {
      keep <- !has | a$altloc == altloc
    }
    a <- a[keep, , drop = FALSE]
  }
  rownames(a) <- NULL
  a
}

# ---- parsers ----------------------------------------------------------------

.pdb_atoms <- function(txt) {
  lines <- strsplit(txt, "\r?\n")[[1]]
  rec <- grepl("^(ATOM  |HETATM)", lines)
  model <- cumsum(grepl("^MODEL ", lines))
  model[model == 0] <- 1L
  at <- formatC(lines[rec], width = -80, flag = "-")
  model <- model[rec]
  name <- trimws(substr(at, 13, 16))
  elem <- trimws(substr(at, 77, 78))
  guess <- sub("^[0-9]*([A-Za-z]{1,2}).*$", "\\1", name)
  guess <- ifelse(nchar(guess) == 2 & !(.normalise_symbol(guess) %in% .element_symbols),
                  substr(guess, 1, 1), guess)
  elem[!nzchar(elem)] <- guess[!nzchar(elem)]
  num <- function(a, b) suppressWarnings(as.numeric(substr(at, a, b)))
  data.frame(record = trimws(substr(at, 1, 6)), serial = suppressWarnings(as.integer(substr(at, 7, 11))),
             atom = name, altloc = trimws(substr(at, 17, 17)),
             resname = trimws(substr(at, 18, 20)), chain = trimws(substr(at, 22, 22)),
             resno = suppressWarnings(as.integer(substr(at, 23, 26))),
             icode = trimws(substr(at, 27, 27)),
             x = num(31, 38), y = num(39, 46), z = num(47, 54),
             occupancy = num(55, 60), b = num(61, 66),
             element = .normalise_symbol(elem), model = as.integer(model),
             stringsAsFactors = FALSE)
}

.cif_atoms <- function(txt) {
  s <- .cif_category(strsplit(txt, "\r?\n")[[1]], "atom_site")
  if (is.null(s) || !nrow(s)) return(.pdb_atoms(""))
  col <- function(...) {
    for (k in c(...)) if (!is.null(s[[k]])) return(s[[k]])
    rep(NA_character_, nrow(s))
  }
  blank <- function(v) { v[is.na(v) | v %in% c("?", ".")] <- ""; v }
  num <- function(v) suppressWarnings(as.numeric(v))
  data.frame(record = col("group_PDB"), serial = suppressWarnings(as.integer(col("id"))),
             atom = col("auth_atom_id", "label_atom_id"), altloc = blank(col("label_alt_id")),
             resname = col("auth_comp_id", "label_comp_id"),
             chain = col("auth_asym_id", "label_asym_id"),
             resno = suppressWarnings(as.integer(col("auth_seq_id", "label_seq_id"))),
             icode = blank(col("pdbx_PDB_ins_code")),
             x = num(col("Cartn_x")), y = num(col("Cartn_y")), z = num(col("Cartn_z")),
             occupancy = num(col("occupancy")), b = num(col("B_iso_or_equiv")),
             element = .normalise_symbol(col("type_symbol")),
             model = suppressWarnings(as.integer(col("pdbx_PDB_model_num"))) %|na|% 1L,
             stringsAsFactors = FALSE)
}

`%|na|%` <- function(a, b) { a[is.na(a)] <- b; a }

# One mmCIF category (loop or key-value form) as a character data frame;
# NULL if absent. Text fields (lines between ';' lines) become one value.
.cif_category <- function(lines, category) {
  pre <- paste0("_", category, ".")
  hit <- which(startsWith(lines, pre))
  if (!length(hit)) return(NULL)
  tok <- function(l) {
    if (!length(l)) return(character())
    scan(text = l, what = "", quote = "\"'", quiet = TRUE, na.strings = character(),
         comment.char = "")
  }
  semi <- function(i) {          # text field starting at line i; returns c(value, next line)
    j <- i + 1L
    while (j <= length(lines) && !startsWith(lines[j], ";")) j <- j + 1L
    c(paste(c(substring(lines[i], 2), lines[seq_len(j - i - 1L) + i]), collapse = "\n"), j + 1L)
  }
  if (hit[1] > 1 && trimws(lines[hit[1] - 1]) == "loop_") {
    cols <- character()
    i <- hit[1]
    while (i <= length(lines) && startsWith(lines[i], pre)) {
      cols <- c(cols, sub(pre, "", trimws(lines[i]), fixed = TRUE))
      i <- i + 1L
    }
    vals <- character()
    while (i <= length(lines) && !grepl("^(#|loop_|_|data_)", lines[i])) {
      if (startsWith(lines[i], ";")) {
        r <- semi(i); vals <- c(vals, r[1]); i <- as.integer(r[2])
      } else {
        j <- i
        while (j <= length(lines) && !grepl("^(#|loop_|_|data_|;)", lines[j])) j <- j + 1L
        vals <- c(vals, tok(lines[i:(j - 1L)]))
        i <- j
      }
    }
    if (length(vals) %% length(cols)) {
      stop("mmCIF category ", category, ": value count does not match the columns.",
           call. = FALSE)
    }
    m <- matrix(vals, ncol = length(cols), byrow = TRUE, dimnames = list(NULL, cols))
    return(as.data.frame(m, stringsAsFactors = FALSE))
  }
  out <- list()
  i <- hit[1]
  while (i <= length(lines) && startsWith(lines[i], pre)) {
    key <- sub(pre, "", sub("\\s.*$", "", lines[i]), fixed = TRUE)
    rest <- trimws(substring(lines[i], nchar(pre) + nchar(key) + 1))
    if (nzchar(rest)) {
      out[[key]] <- tok(rest)[1]; i <- i + 1L
    } else if (i < length(lines) && startsWith(lines[i + 1], ";")) {
      r <- semi(i + 1L); out[[key]] <- r[1]; i <- as.integer(r[2])
    } else {
      out[[key]] <- tok(lines[i + 1])[1]; i <- i + 2L
    }
  }
  as.data.frame(out, stringsAsFactors = FALSE)
}

# ---- writer -----------------------------------------------------------------

# PDB ATOM/HETATM lines from an atom table (structure_atoms() columns)
.pdb_atom_lines <- function(a, serial = seq_len(nrow(a))) {
  nm <- ifelse(nchar(a$atom) < 4 & nchar(a$element) == 1, paste0(" ", a$atom), a$atom)
  rec <- ifelse(a$record %in% c("ATOM", "HETATM"), a$record, "HETATM")
  chain <- substr(ifelse(is.na(a$chain) | !nzchar(a$chain), "A", a$chain), 1, 1)
  occ <- if (is.null(a$occupancy)) 1 else ifelse(is.na(a$occupancy), 1, a$occupancy)
  b <- if (is.null(a$b)) 0 else ifelse(is.na(a$b), 0, a$b)
  sprintf("%-6s%5d %-4s%1s%3s %1s%4d%1s   %8.3f%8.3f%8.3f%6.2f%6.2f          %2s",
          rec, serial %% 100000L, substr(nm, 1, 4), substr(a$altloc %||% "", 1, 1),
          substr(a$resname, 1, 3), chain, as.integer(a$resno) %% 10000L,
          substr(ifelse(is.na(a$icode), "", a$icode), 1, 1),
          a$x, a$y, a$z, occ, b, toupper(a$element))
}

# PDB text; with a list of coordinate matrices, one MODEL per frame
.pdb_text <- function(a, frames = NULL, title = NULL) {
  head <- if (!is.null(title) && nzchar(title)) sprintf("TITLE     %s", substr(title, 1, 70))
  if (is.null(frames)) return(paste(c(head, .pdb_atom_lines(a), "END"), collapse = "\n"))
  body <- unlist(lapply(seq_along(frames), function(k) {
    f <- a
    f$x <- frames[[k]][, 1]; f$y <- frames[[k]][, 2]; f$z <- frames[[k]][, 3]
    c(sprintf("MODEL     %4d", k), .pdb_atom_lines(f), "ENDMDL")
  }))
  paste(c(head, body, "END"), collapse = "\n")
}

# Calpha atoms of amino-acid residues (residues with N, CA and C)
.ca_atoms <- function(a) {
  key <- paste(a$chain, a$resno, a$icode, sep = "|")
  bb <- tapply(a$atom, key, function(v) all(c("N", "CA", "C") %in% v))
  ca <- a[a$atom == "CA" & a$element == "C" & bb[key], , drop = FALSE]
  ca <- ca[!duplicated(paste(ca$chain, ca$resno, ca$icode)), , drop = FALSE]
  rownames(ca) <- NULL
  ca
}

.aa1 <- c(ALA = "A", ARG = "R", ASN = "N", ASP = "D", CYS = "C", GLN = "Q", GLU = "E",
          GLY = "G", HIS = "H", ILE = "I", LEU = "L", LYS = "K", MET = "M", PHE = "F",
          PRO = "P", SER = "S", THR = "T", TRP = "W", TYR = "Y", VAL = "V", MSE = "M",
          SEC = "U", PYL = "O", HID = "H", HIE = "H", HIP = "H")
