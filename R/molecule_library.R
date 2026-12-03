#' Molecule libraries
#'
#' A molecule library is a multi-record SDF file in which every record
#' carries data fields that describe the molecule. Ouroboros comes with two
#' libraries, optimised at the B3LYP/6-31G* level (HI: def2-SVP with its
#' effective core potential) and symmetrised to their point groups
#' (`tools/make_molecule_library.R` in the package sources):
#'
#' * `"molecules"`, the starter library of 40 common molecules: diatomics,
#'   small polyatomics, hydrocarbons and pi systems, functional groups,
#'   drugs and dyes, and special cases (SF6, ferrocene, Cr(CO)6).
#' * `"biomolecules"`: the nucleobases (A, G, C, T, U and hypoxanthine, the
#'   purines as 9H tautomers) and the 22 genetically encoded amino acids (L,
#'   neutral forms as in the gas phase), grouped by side chain.
#'
#' Libraries are written in the V3000 format, whose coordinates have 10
#' decimals: exact symmetry is kept, so PySCF finds the full point group
#' (`symmetry = TRUE`). The molecules are oriented in PySCF's symmetry frame
#' (main axis along z).
#'
#' * `molecule_library()` reads a library: the starter library, or a file of
#'   your own.
#' * `library_molecule()` takes one molecule from a library, and
#'   `library_mole()` builds a PySCF `Mole` from it with its charge and spin.
#' * `write_molecule_library()` writes molecules as a library, filling in the
#'   fields it can work out (name, formula, charge, spin).
#' * `as.data.frame()` gives the table of the fields, one row per molecule.
#'
#' The data fields (all optional except `NAME`, which defaults to the title):
#'
#' * `NAME`: the key, e.g. `"benzene"`; `TITLE` is the SDF title line.
#' * `CATEGORY`, `FORMULA` (Hill order), `PUBCHEM_CID`, `SMILES`.
#' * `CHARGE` and `SPIN` (PySCF's `2S`, the number of unpaired electrons).
#' * `POINT_GROUP`: PySCF's name, e.g. `"D6h"`, `"Dooh"` (D&infin;h), usable
#'   as `symmetry = ` in `gto_M()`.
#' * `CAPTION` (one line) and `DESCRIPTION` (a few sentences), HTML allowed:
#'   shown by [NGLVieweR_library()].
#' * `GEOMETRY`: how the coordinates were made; `ENERGY`: the energy at
#'   that level (Hartree), when known.
#'
#' Any other fields are kept. Subsetting with `[` keeps the class, e.g.
#' `lib[c("water", "benzene")]`.
#'
#' @param file A library file (SDF), or the name of a library that comes
#'   with Ouroboros, `"molecules"` or `"biomolecules"`. `NULL` for the
#'   starter library (`"molecules"`).
#' @param x For `write_molecule_library()`: a named list of molecules (or an
#'   `ouroboros_library`); the names become `NAME`. For the methods: an
#'   `ouroboros_library`.
#' @param name The `NAME` of a molecule, or its title (case is ignored).
#' @param library A library from `molecule_library()`, a file or the name
#'   of a library that comes with Ouroboros; `NULL` for the starter library.
#' @param category,caption,description,point_group,charge,spin Optional
#'   values of these fields for `write_molecule_library()`, one per molecule
#'   (or one for all); `NULL` keeps the molecules' own values. `charge`
#'   defaults to the sum of the formal charges and `spin` to 0.
#' @param basis Basis set, passed to `gto_M()`.
#' @param ... For `library_mole()`: further arguments of `gto_M()` (e.g.
#'   `symmetry = TRUE`, `verbose`). Otherwise unused.
#' @return `molecule_library()`: an `ouroboros_library`, a named list of
#'   `ouroboros_molecule`s whose `properties` attribute holds the fields.
#'   `library_molecule()`: an `ouroboros_molecule`. `library_mole()`: a PySCF
#'   `Mole`. `write_molecule_library()`: the SDF text (invisibly when `file`
#'   is given). `as.data.frame()`: a data frame.
#' @seealso [NGLVieweR_library()] for the gallery, [read_sdf()],
#'   [pubchem_molecule()] and [smiles_molecule()] for molecules to add.
#' @examples
#' lib <- molecule_library()
#' lib
#' head(as.data.frame(lib)[, c("name", "formula", "point_group")])
#' benzene <- library_molecule("benzene")
#' \dontrun{
#' mol <- library_mole("oxygen", basis = "cc-pvdz")   # spin = 2 from the library
#' NGLVieweR_library()                               # all molecules in one gallery
#' NGLVieweR_library("biomolecules")                 # nucleobases and amino acids
#'
#' # a library of your own
#' mine <- list(water = library_molecule("water"),
#'              caffeine = pubchem_molecule("caffeine"))
#' write_molecule_library(mine, "my_molecules.sdf", category = "examples",
#'                        caption = c("Water", "Caffeine from PubChem"))
#' NGLVieweR_library(molecule_library("my_molecules.sdf"))
#' }
#' @export
molecule_library <- function(file = NULL) {
  if (is.null(file)) file <- "molecules"
  if (is.character(file) && length(file) == 1 && !grepl("\n", file) && !file.exists(file)) {
    if (!file %in% .library_sets) {
      stop("no file or library '", file, "'; the libraries that come with Ouroboros: ",
           paste(.library_sets, collapse = ", "), ".", call. = FALSE)
    }
    set <- file
    file <- .starter_library(file)
  } else {
    set <- NULL
  }
  mols <- read_sdf(file, record = NULL)
  lib <- .as_library(mols)
  attr(lib, "set") <- set
  lib
}

# The libraries that come with Ouroboros (inst/extdata/<set>.sdf)
.library_sets <- c("molecules", "biomolecules")

.starter_library <- function(set = "molecules") {
  f <- system.file("extdata", paste0(set, ".sdf"), package = "Ouroboros")
  if (!nzchar(f)) stop("the library '", set, "' (extdata/", set, ".sdf) is not installed.",
                       call. = FALSE)
  f
}

.as_library <- function(mols) {
  nm <- vapply(seq_along(mols), function(k) {
    p <- attr(mols[[k]], "properties")[["NAME"]]
    if (!is.null(p) && nzchar(p)) return(p)
    t <- attr(mols[[k]], "title")
    if (!is.null(t) && nzchar(t)) t else sprintf("molecule_%d", k)
  }, "")
  if (anyDuplicated(nm)) {
    warning("duplicated names in the library: ", paste(unique(nm[duplicated(nm)]), collapse = ", "),
            "; made unique.", call. = FALSE)
    nm <- make.unique(nm, sep = "_")
  }
  names(mols) <- nm
  structure(mols, class = c("ouroboros_library", "list"))
}

#' @rdname molecule_library
#' @export
library_molecule <- function(name, library = NULL) {
  lib <- .get_library(library)
  k <- .library_index(lib, name)
  lib[[k]]
}

#' @rdname molecule_library
#' @export
library_mole <- function(name, library = NULL, basis = "sto-3g", ...) {
  .need_rpyscf()
  m <- library_molecule(name, library)
  p <- attr(m, "properties")
  num <- function(v, default) if (is.null(v) || !nzchar(v)) default else as.integer(v)
  args <- utils::modifyList(list(atom = as_atom(m, digits = 10), basis = basis,
                                 charge = num(p$CHARGE, sum(m$formal_charge)),
                                 spin = num(p$SPIN, 0L)), list(...))
  do.call(RPySCF::gto_M, args)
}

.get_library <- function(library) {
  if (is.null(library)) return(molecule_library())
  if (inherits(library, "ouroboros_library")) return(library)
  if (is.character(library) && length(library) == 1) return(molecule_library(library))
  if (is.list(library)) return(.as_library(library))
  stop("library must be an ouroboros_library or a file.", call. = FALSE)
}

.library_index <- function(lib, name) {
  if (length(name) != 1) stop("give one name.", call. = FALSE)
  titles <- vapply(lib, function(m) attr(m, "title") %||% "", "")
  k <- which(tolower(names(lib)) == tolower(name))
  if (!length(k)) k <- which(tolower(titles) == tolower(name))
  if (!length(k)) {
    stop("no molecule '", name, "' in the library; names: ",
         paste(names(lib), collapse = ", "), ".", call. = FALSE)
  }
  k[1]
}

#' @rdname molecule_library
#' @export
write_molecule_library <- function(x, file = NULL, category = NULL, caption = NULL,
                                   description = NULL, point_group = NULL,
                                   charge = NULL, spin = NULL) {
  if (inherits(x, c("ouroboros_molecule", "data.frame"))) x <- list(x)
  if (!is.list(x) || !length(x)) stop("give a list of molecules.", call. = FALSE)
  n <- length(x)
  nm <- names(x) %||% rep("", n)
  val <- function(v, k) if (is.null(v)) NULL else rep_len(v, n)[[k]]
  mols <- lapply(seq_len(n), function(k) {
    m <- as_molecule(x[[k]])
    p <- attr(m, "properties") %||% list()
    title <- attr(m, "title")
    if (nzchar(nm[k])) p$NAME <- nm[k]
    if (is.null(p$NAME) || !nzchar(p$NAME)) {
      p$NAME <- if (!is.null(title) && nzchar(title)) title else sprintf("molecule_%d", k)
    }
    if (is.null(title) || !nzchar(title)) attr(m, "title") <- p$NAME
    set <- function(field, v, default = NULL) {
      if (!is.null(v)) p[[field]] <<- v
      else if (is.null(p[[field]]) && !is.null(default)) p[[field]] <<- default
    }
    set("CATEGORY", val(category, k))
    set("FORMULA", NULL, .hill_formula(m$symbol))
    set("CHARGE", val(charge, k), sum(m$formal_charge))
    set("SPIN", val(spin, k), 0L)
    set("POINT_GROUP", val(point_group, k))
    set("CAPTION", val(caption, k))
    set("DESCRIPTION", val(description, k))
    # the library fields first, in their usual order
    first <- c("NAME", "CATEGORY", "FORMULA", "PUBCHEM_CID", "SMILES", "CHARGE", "SPIN",
               "POINT_GROUP", "CAPTION", "DESCRIPTION", "GEOMETRY", "ENERGY")
    attr(m, "properties") <- p[c(intersect(first, names(p)), setdiff(names(p), first))]
    m
  })
  write_sdf(mols, file = file, properties = TRUE, version = "V3000")
}

#' @rdname molecule_library
#' @export
as.data.frame.ouroboros_library <- function(x, ...) {
  fields <- c("CATEGORY", "FORMULA", "POINT_GROUP", "CHARGE", "SPIN", "PUBCHEM_CID",
              "SMILES", "CAPTION")
  get <- function(m, f) attr(m, "properties")[[f]] %||% NA_character_
  df <- data.frame(name = names(x),
                   title = vapply(x, function(m) attr(m, "title") %||% NA_character_, ""),
                   atoms = vapply(x, nrow, 0L), stringsAsFactors = FALSE)
  for (f in fields) df[[tolower(f)]] <- vapply(x, get, "", f = f)
  for (f in c("charge", "spin", "pubchem_cid")) df[[f]] <- suppressWarnings(as.integer(df[[f]]))
  rownames(df) <- NULL
  df
}

#' @export
print.ouroboros_library <- function(x, ...) {
  df <- as.data.frame(x)
  cats <- unique(stats::na.omit(df$category))
  cat("<ouroboros_library> ", nrow(df), " molecules",
      if (length(cats)) paste0(" in ", length(cats), " categories"), "\n", sep = "")
  print(df[, c("name", "formula", "atoms", "point_group", "category")], row.names = FALSE)
  invisible(x)
}

#' @export
`[.ouroboros_library` <- function(x, i) {
  structure(unclass(x)[i], class = class(x), set = attr(x, "set"))
}

#' A gallery of a molecule library
#'
#' Shows all molecules of a library (or some of them) in one interactive
#' viewer with a grid of pictures below it ([NGLVieweR_gallery()]); clicking
#' a picture loads that molecule into the viewer. Each picture has the
#' title, the formula and point group, the `CAPTION` of the library, and a
#' "more" link that opens the `DESCRIPTION` in a floating box.
#'
#' @param library A library from [molecule_library()], a file, or the name
#'   of a library that comes with Ouroboros (`"molecules"`, `"biomolecules"`);
#'   `NULL` for the starter library.
#' @param names,category Molecules to show, by `NAME` or `CATEGORY`
#'   (`NULL`: all). The molecules are shown in library order.
#' @param representation,param Representation of the molecules, as in
#'   [NGLVieweR_mole()].
#' @param view Orientation, as in [NGLVieweR_mole()]; `"spread"` (default)
#'   turns each molecule so that no atom hides another.
#' @param styles Drawing styles for a style button ([addStyleToggle()]),
#'   the first one shown at the start; `NULL` for no button.
#' @param multiple_bonds Draw double and triple bonds, with a button to
#'   show or hide them ([addBondOrderToggle()]); `FALSE` for single sticks
#'   and no button.
#' @param intro A short introduction above the viewer (HTML). `NULL`: the
#'   introduction of a library that comes with Ouroboros, none for other
#'   libraries; `FALSE`: none.
#' @param details Show the formula and point group in the captions.
#' @param width,aspect Width of the viewer (CSS; default 90 % of the page)
#'   and its width-to-height ratio, kept when the page is resized (default
#'   960 / 500, the htmlwidgets default size); see [NGLVieweR_gallery()].
#'   The name of the molecule shown, with its formula, is written at the
#'   top of the viewer.
#' @param ncol Pictures per row.
#' @param ... Further arguments of [NGLVieweR_gallery()] (e.g. `start`,
#'   `factor`, `hint`).
#' @return A browsable tag list (the introduction, the viewer and the
#'   pictures), for [save_html_page()] or a Quarto/R Markdown page.
#' @seealso [molecule_library()], [NGLVieweR_gallery()].
#' @examples
#' \dontrun{
#' NGLVieweR_library()
#' NGLVieweR_library(category = "hydrocarbons and pi systems", representation = "licorice")
#' NGLVieweR_library("biomolecules", category = "nucleobases")
#' NGLVieweR_library(molecule_library("my_molecules.sdf"),
#'                   intro = "<h2>My molecules</h2><p>Molecules of my project.</p>")
#' save_html_page(NGLVieweR_library(), "molecules.html", title = "Molecule library")
#' }
#' @export
NGLVieweR_library <- function(library = NULL, names = NULL, category = NULL,
                              representation = "ball+stick", param = list(),
                              view = "spread", styles = c("ball+stick", "spacefill"),
                              multiple_bonds = TRUE, intro = NULL,
                              details = TRUE, ncol = 4, width = "90%", aspect = 960 / 500,
                              ...) {
  lib <- .get_library(library)
  keep <- rep(TRUE, length(lib))
  if (!is.null(names)) {
    k <- vapply(names, function(n) .library_index(lib, n), 0L)
    keep <- seq_along(lib) %in% k
  }
  if (!is.null(category)) {
    cat_of <- vapply(lib, function(m) attr(m, "properties")$CATEGORY %||% "", "")
    bad <- setdiff(category, cat_of)
    if (length(bad)) {
      stop("no category ", paste0("'", bad, "'", collapse = ", "), "; categories: ",
           paste(unique(cat_of), collapse = ", "), ".", call. = FALSE)
    }
    keep <- keep & cat_of %in% category
  }
  lib <- lib[keep]
  if (!length(lib)) stop("no molecules selected.", call. = FALSE)
  views <- lapply(lib, function(m) {
    w <- NGLVieweR_mole(m, representation = representation, param = param, view = view)
    if (length(styles)) {
      st <- unique(c(representation, styles))
      if (length(st) > 1) w <- addStyleToggle(w, st)
    }
    if (isTRUE(multiple_bonds)) w <- addBondOrderToggle(w)
    w
  })
  titles <- vapply(seq_along(lib), function(k) attr(lib[[k]], "title") %||% base::names(lib)[k], "")
  captions <- vapply(lib, .library_caption, "", details = details)
  # the name over the viewer, formula in parentheses
  labels <- vapply(seq_along(lib), function(k) {
    f <- attr(lib[[k]], "properties")$FORMULA
    paste0(titles[k], if (!is.null(f) && nzchar(f)) paste0(" (", .html_formula(f), ")"))
  }, "")
  g <- NGLVieweR_gallery(views, titles = titles, captions = captions,
                         ncol = min(as.integer(ncol), length(lib)), labels = labels,
                         width = width, aspect = aspect, ...)
  if (is.null(intro)) intro <- .library_intro[attr(lib, "set") %||% ""]
  if (isFALSE(intro) || !length(intro) || is.na(intro[[1]]) || !nzchar(intro[[1]])) return(g)
  w <- width %||% g[[1]]$width %||% "960px"
  htmltools::browsable(htmltools::tagList(
    htmltools::div(class = "ouroboros-intro",
                   style = paste0("max-width: ", if (is.numeric(w)) paste0(w, "px") else w,
                                  "; margin-bottom: 8px;"),
                   htmltools::HTML(intro[[1]])),
    g))
}

# Introductions of the libraries that come with Ouroboros
.library_controls <- paste(
  "Click a picture to load the molecule into the viewer above, where it can be turned",
  "and zoomed. The buttons in the viewer switch between ball-and-stick and space-filling",
  "models and show or hide double and triple bonds; <i>more</i> under a picture opens a",
  "short description.")
.library_intro <- c(
  molecules = paste0(
    "<h2>Molecule library</h2><p>Forty common molecules, from hydrogen to a",
    " transition-metal complex, grouped by kind: diatomics, small polyatomics,",
    " hydrocarbons and &pi; systems, functional groups, drugs and dyes, and special",
    " cases. The geometries are optimised at the B3LYP/6-31G* level and symmetrised to",
    " their point groups, so they can be used directly to start calculations",
    " (<code>library_mole()</code>). Each caption gives the formula and the point group.",
    "</p><p>", .library_controls, "</p>"),
  biomolecules = paste0(
    "<h2>Nucleobases and amino acids</h2><p>The building blocks of nucleic acids and",
    " proteins: the five bases of DNA and RNA with hypoxanthine, and the 22 genetically",
    " encoded amino acids, grouped by the character of their side chains. They are shown",
    " as isolated neutral molecules, as in the gas phase: the amino acids are not",
    " zwitterions and their side chains are not ionised, and the purines are the 9H",
    " tautomers that bind to the sugar in nucleotides. The geometries are optimised at",
    " the B3LYP/6-31G* level.</p><p>", .library_controls, "</p>"))

.library_caption <- function(m, details = TRUE) {
  p <- attr(m, "properties")
  line1 <- if (isTRUE(details)) {
    paste(c(if (!is.null(p$FORMULA)) .html_formula(p$FORMULA),
            if (!is.null(p$POINT_GROUP) && nzchar(p$POINT_GROUP)) .html_point_group(p$POINT_GROUP),
            if (isTRUE(suppressWarnings(as.integer(p$SPIN)) > 0)) sprintf("2S = %s", p$SPIN)),
          collapse = " &middot; ")
  }
  more <- if (!is.null(p$DESCRIPTION) && nzchar(p$DESCRIPTION)) .more_box(p$DESCRIPTION)
  parts <- c(if (length(line1) && nzchar(line1)) line1,
             paste(c(p$CAPTION, more), collapse = " "))
  paste(parts[nzchar(parts)], collapse = "<br>")
}

# "C6H6" -> "C<sub>6</sub>H<sub>6</sub>"
.html_formula <- function(f) gsub("([0-9]+)", "<sub>\\1</sub>", f)

# PySCF point-group names as HTML: "D6h" -> "D<sub>6h</sub>", "Dooh" -> D-infinity-h
.html_point_group <- function(g) {
  sub_part <- substring(g, 2)
  if (!nzchar(sub_part)) return(g)
  sub_part <- sub("^oo", "&infin;", sub_part)
  paste0(substr(g, 1, 1), "<sub>", sub_part, "</sub>")
}

# A "more" link in a gallery caption that opens a floating box with a
# longer text (inline handlers: the click must not reach the picture cell,
# which would load the picture into the viewer). As in
# demo/atomic_orbitals.R.
.more_box <- function(text) {
  toggle <- paste0("event.preventDefault(); event.stopPropagation(); ",
                   "var b = this.parentNode.querySelector('.ouro-more-box'); ",
                   "b.style.display = b.style.display === 'block' ? 'none' : 'block';")
  close <- paste0("event.preventDefault(); event.stopPropagation(); ",
                  "this.parentNode.style.display = 'none';")
  paste0(
    '<span style="position: relative; display: inline-block;">',
    '<a href="#" onclick="', toggle, '">more</a>',
    '<span class="ouro-more-box" onclick="event.stopPropagation();" style="display: none; ',
    'position: absolute; z-index: 20; bottom: 1.5em; left: -160px; width: 340px; ',
    'padding: 8px 10px; background: #fffdf3; border: 1px solid #c9c2a0; border-radius: 4px; ',
    'box-shadow: 0 2px 8px rgba(0, 0, 0, 0.25); text-align: left; color: #222; ',
    'font-size: 112%; line-height: 1.35; cursor: auto;">', text,
    ' <a href="#" onclick="', close, '">close</a></span></span>')
}
