#' Crystal structures from CIF files and the Crystallography Open Database
#'
#' `read_cif()` reads a small-molecule or inorganic CIF (CIF 1.1, as written
#' by SHELXL and served by the COD, CSD and ICSD): the unit cell, the
#' symmetry operators and the atom sites in fractional coordinates. It
#' returns an `ouroboros_molecule` with Cartesian coordinates (Angstrom; the
#' standard setting with **a** along x and **b** in the xy plane, as in PDB
#' CRYST1 records) and the cell in the attribute `cell`.
#' Macromolecular mmCIF files are read with [read_structure()].
#'
#' `expand` chooses what is returned:
#' * `"molecules"` (default): the symmetry operators are applied and every
#'   molecule with its centre in the unit cell is returned whole, i.e.
#'   molecules cut by the cell faces are joined again (through a periodic
#'   bond graph, bonds by covalent radii times `tolerance`). The column
#'   `molecule` numbers them. Atoms that form an extended network (salts,
#'   minerals, metals, frameworks) have no discrete molecules; they are
#'   returned as in `"cell"` with a message.
#' * `"cell"`: all atoms in the unit cell (fractional coordinates in
#'   \[0, 1)).
#' * `"asymmetric"`: the atom sites as listed in the file.
#'
#' `cells` repeats the result along **a**, **b** and **c** (e.g.
#' `c(2, 2, 2)`), which gives packing pictures and supercells.
#'
#' Symmetry operators are taken from `_space_group_symop_operation_xyz` or
#' `_symmetry_equiv_pos_as_xyz`. When a file has none (only the space-group
#' symbol), they are generated from the Hall symbol, or else the
#' Hermann-Mauguin symbol, with the Python package 'spglib' (optional;
#' `pip install spglib` in the Python used by reticulate).
#'
#' Disorder: with `disorder = "first"` only the first disorder group (the
#' lowest `_atom_site_disorder_group`, and atoms without one) is kept;
#' `"all"` keeps every site. Partial occupancies are kept in the column
#' `occupancy` when any is below 1. Dummy atoms (`_atom_site_calc_flag dum`)
#' are dropped.
#'
#' The result has no bond table: viewers and [write_sdf()] guess bonds from
#' distances, and [molecule_inchi()] assigns bond orders from the
#' coordinates. Use [molecule_fragments()] to split it into molecules.
#'
#' `cod_cif()` downloads a CIF from the COD (<https://www.crystallography.net/cod/>)
#' by its 7-digit COD ID, `cod_crystal()` reads it with `read_cif()`, and
#' `cod_search()` searches the COD (by text, formula or elements) and
#' returns a data frame of entries.
#'
#' @param x A file path or the CIF text.
#' @param block Data block to read: a number or the block name (after
#'   `data_`).
#' @param expand `"molecules"`, `"cell"` or `"asymmetric"` (see above).
#' @param cells Number of cells along **a**, **b**, **c** (recycled to
#'   length 3).
#' @param disorder `"first"` or `"all"` (see above).
#' @param tolerance Bond criterion for joining molecules: distance below
#'   `tolerance` times the sum of the covalent radii.
#' @return `read_cif()`, `cod_crystal()`: an `ouroboros_molecule` with the
#'   attributes `cell` (a list: `a`, `b`, `c`, `alpha`, `beta`, `gamma`,
#'   `volume`, `vectors` (rows **a**, **b**, **c** in Angstrom), `spacegroup`,
#'   `spacegroup_number`, `hall`, `symops`, `expand`, `cells`, `network`
#'   (`TRUE` when extended networks were found, `NA` when not tested),
#'   `molecules_per_cell`) and `properties`
#'   (formula, names, COD ID, DOI, temperature). `cod_cif()`: the CIF text
#'   (invisibly when `file` is given). `cod_search()`: a data frame.
#' @seealso [NGLVieweR_crystal()], [pyscf_cell()], [read_structure()],
#'   [molecule_fragments()].
#' @references Grazulis, S., Chateigner, D., Downs, R. T., Yokochi, A. F. T.,
#'   Quiros, M., Lutterotti, L., Manakova, E., Butkus, J., Moeck, P. and
#'   Le Bail, A. (2009). Crystallography Open Database - an open-access
#'   collection of crystal structures. *J. Appl. Cryst.* 42, 726-729.
#'   \doi{10.1107/S0021889809016690}
#'
#'   Togo, A., Shinohara, K. and Tanaka, I. (2024). Spglib: a software
#'   library for crystal symmetry search. *Sci. Technol. Adv. Mater.: Methods*
#'   4, 2384822. \doi{10.1080/27660400.2024.2384822}
#' @examples
#' f <- system.file("extdata", "cod", "2100348.cif", package = "Ouroboros")
#' bz <- read_cif(f)                       # benzene, Pbca, 4 molecules
#' bz
#' attr(bz, "cell")[c("a", "b", "c", "spacegroup")]
#' table(bz$molecule)
#' nrow(read_cif(f, expand = "asymmetric"))  # half a molecule
#' \dontrun{
#' cod_search(text = "aspirin")[, c("file", "formula", "sg", "year")]
#' asp <- cod_crystal(1516479)
#' NGLVieweR_crystal(asp)
#' }
#' @export
read_cif <- function(x, block = 1, expand = c("molecules", "cell", "asymmetric"),
                     cells = 1, disorder = c("first", "all"), tolerance = 1.2) {
  expand <- match.arg(expand)
  disorder <- match.arg(disorder)
  cells <- rep_len(as.integer(cells), 3)
  if (any(is.na(cells) | cells < 1)) stop("read_cif: 'cells' must be positive.", call. = FALSE)
  blocks <- .cif_parse(.read_text(x))
  if (!length(blocks)) stop("read_cif: no data_ block found.", call. = FALSE)
  bi <- if (is.character(block)) match(tolower(block), tolower(names(blocks))) else
    if (block >= 1 && block <= length(blocks)) as.integer(block) else NA_integer_
  b <- if (is.na(bi)) NULL else blocks[[bi]]
  if (is.null(b)) {
    stop("read_cif: block ", block, " not found (blocks: ",
         paste(names(blocks), collapse = ", "), ").", call. = FALSE)
  }
  tags <- c(names(b$items), unlist(lapply(b$loops, names)))
  if (any(startsWith(tags, "_atom_site."))) {
    stop("read_cif: this is a macromolecular mmCIF file; read it with read_structure().",
         call. = FALSE)
  }
  num <- function(v) suppressWarnings(as.numeric(sub("\\(.*$", "", v)))
  par <- num(vapply(c("_cell_length_a", "_cell_length_b", "_cell_length_c", "_cell_angle_alpha",
                      "_cell_angle_beta", "_cell_angle_gamma"),
                    function(k) .cif_item(b, k) %||% NA_character_, ""))
  if (anyNA(par[1:3])) stop("read_cif: no unit cell (_cell_length_*).",
                                                 call. = FALSE)
  par[4:6][is.na(par[4:6])] <- 90
  L <- .cell_vectors(par)
  # atom sites
  s <- .cif_loop(b, "_atom_site_label")
  if (is.null(s)) s <- .cif_loop(b, "_atom_site_fract_x")
  if (is.null(s) || is.null(s[["_atom_site_fract_x"]])) {
    stop("read_cif: no atom sites (_atom_site_fract_x).", call. = FALSE)
  }
  col <- function(k) s[[k]] %||% rep(NA_character_, nrow(s))
  lab <- col("_atom_site_label")
  lab[is.na(lab)] <- paste0("X", seq_len(sum(is.na(lab))))
  typ <- col("_atom_site_type_symbol")
  el <- ifelse(is.na(typ) | typ %in% c("?", "."), lab, typ)
  el <- sub("^([A-Za-z]{1,2}).*$", "\\1", el)
  el2 <- paste0(toupper(substr(el, 1, 1)), tolower(substr(el, 2, 2)))
  el <- ifelse(el2 %in% .element_symbols, el2, toupper(substr(el, 1, 1)))
  f <- cbind(num(col("_atom_site_fract_x")), num(col("_atom_site_fract_y")),
             num(col("_atom_site_fract_z")))
  occ <- num(col("_atom_site_occupancy"))
  occ[is.na(occ)] <- 1
  keep <- !is.na(rowSums(f)) & !(tolower(col("_atom_site_calc_flag")) %in% "dum") &
    el %in% .element_symbols
  grp <- suppressWarnings(as.integer(col("_atom_site_disorder_group")))
  if (disorder == "first" && any(!is.na(grp) & grp != 0)) {
    g0 <- min(abs(grp[!is.na(grp) & grp != 0]))
    keep <- keep & (is.na(grp) | grp == 0 | abs(grp) == g0)
  }
  lab <- lab[keep]; el <- el[keep]; f <- f[keep, , drop = FALSE]; occ <- occ[keep]
  # symmetry operators
  ops <- NULL
  for (tag in c("_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz")) {
    lp <- .cif_loop(b, tag)
    if (!is.null(lp)) { ops <- lp[[tag]]; break }
    v <- .cif_item(b, tag)
    if (!is.null(v)) { ops <- v; break }
  }
  sg <- .cif_item(b, "_space_group_name_h-m_alt") %||% .cif_item(b, "_symmetry_space_group_name_h-m") %||% NA_character_
  sgn <- suppressWarnings(as.integer(.cif_item(b, "_space_group_it_number") %||%
                                       .cif_item(b, "_symmetry_int_tables_number") %||% NA))
  hall <- .cif_item(b, "_space_group_name_hall") %||% .cif_item(b, "_symmetry_space_group_name_hall")
  if (is.null(ops)) {
    if (gsub("\\s", "", toupper(sg)) %in% "P1" || identical(sgn, 1L) || expand == "asymmetric") {
      ops <- "x,y,z"
    } else {
      ops <- .symops_spglib(hall, sg)
    }
  }
  site <- seq_len(nrow(f))
  mol_id <- NULL
  network <- NA
  per_cell <- NULL
  if (expand != "asymmetric") {
    so <- lapply(ops, .symop_parse)
    ff <- do.call(rbind, lapply(so, function(o) f %*% t(o$R) + matrix(o$t, nrow(f), 3, byrow = TRUE)))
    ss <- rep(site, length(so))
    ff <- ff - floor(ff + 1e-8)
    ff[abs(ff - 1) < 1e-8] <- 0
    # remove copies of the same site that coincide (special positions)
    dup <- logical(nrow(ff))
    for (k in site) {
      i <- which(ss == k)
      if (length(i) < 2) next
      for (a in seq_along(i)[-1]) {
        d <- sweep(ff[i[seq_len(a - 1)], , drop = FALSE], 2, ff[i[a], ])
        d <- d - round(d)
        if (any(!dup[i[seq_len(a - 1)]] & sqrt(rowSums((d %*% L)^2)) < 0.2)) dup[i[a]] <- TRUE
      }
    }
    f <- ff[!dup, , drop = FALSE]
    site <- ss[!dup]
    if (expand == "molecules") {
      u <- .unwrap_molecules(f, el[site], L, tolerance)
      f <- u$f
      mol_id <- u$molecule
      o <- order(mol_id, seq_along(mol_id))
      f <- f[o, , drop = FALSE]; site <- site[o]; mol_id <- mol_id[o]
      network <- u$network
      if (u$network) {
        message("read_cif: ", sum(u$extended), " atoms form an extended network (no ",
                "discrete molecules); they are given as in the unit cell.")
      }
    }
  }
  if (any(cells > 1)) {
    sh <- as.matrix(expand.grid(0:(cells[1] - 1), 0:(cells[2] - 1), 0:(cells[3] - 1)))
    n0 <- nrow(f)
    f <- do.call(rbind, lapply(seq_len(nrow(sh)), function(k)
      f + matrix(sh[k, ], n0, 3, byrow = TRUE)))
    if (!is.null(mol_id)) {
      nm <- max(mol_id)
      per_cell <- nm
      mol_id <- unlist(lapply(seq_len(nrow(sh)) - 1L, function(k) mol_id + k * nm))
    }
    site <- rep(site, nrow(sh))
  }
  xyz <- f %*% L
  name <- .cif_item(b, "_chemical_name_common") %||% .cif_item(b, "_chemical_name_mineral") %||%
    .cif_item(b, "_chemical_name_systematic")
  formula <- .cif_item(b, "_chemical_formula_sum")
  cod <- .cif_item(b, "_cod_database_code")
  title <- paste(c(if (!is.null(name)) gsub("\\s+", " ", trimws(name)) else formula,
                   if (!is.null(cod)) paste0("(COD ", cod, ")")), collapse = " ")
  m <- molecule(el[site], xyz[, 1], xyz[, 2], xyz[, 3], label = lab[site], title = title)
  if (!is.null(mol_id)) m$molecule <- as.integer(mol_id)
  if (any(occ < 1)) m$occupancy <- occ[site]
  attr(m, "cell") <- list(a = par[1], b = par[2], c = par[3], alpha = par[4], beta = par[5],
                          gamma = par[6], volume = abs(det(L)), vectors = L,
                          spacegroup = sg, spacegroup_number = sgn, hall = hall, symops = ops,
                          expand = expand, cells = cells, network = network,
                          molecules_per_cell = per_cell %||% (if (!is.null(mol_id)) max(mol_id)))
  attr(m, "properties") <- Filter(Negate(is.null), list(
    block = names(blocks)[bi], formula = formula, name = name,
    mineral = .cif_item(b, "_chemical_name_mineral"), cod_id = cod,
    doi = .cif_item(b, "_journal_paper_doi"), temperature = num(.cif_item(b, "_cell_measurement_temperature") %||%
                                                                  .cif_item(b, "_diffrn_ambient_temperature"))))
  m
}

#' @rdname read_cif
#' @param id A COD ID (number or string, e.g. `1516479`).
#' @param file `NULL` to return the CIF text, or a file path to write it to.
#' @export
cod_cif <- function(id, file = NULL) {
  id <- trimws(as.character(id))
  if (!grepl("^[0-9]{7}$", id)) stop("cod_cif: a COD ID has 7 digits, e.g. 1516479.", call. = FALSE)
  txt <- .rest_get(paste0("https://www.crystallography.net/cod/", id, ".cif"), "COD")
  if (is.null(file)) return(txt)
  writeLines(txt, file, sep = "")
  invisible(txt)
}

#' @rdname read_cif
#' @param ... For `cod_crystal()`: passed to `read_cif()`.
#' @export
cod_crystal <- function(id, ...) {
  m <- read_cif(cod_cif(id), ...)
  attr(m, "properties")$cod_id <- attr(m, "properties")$cod_id %||% as.character(id)
  m
}

#' @rdname read_cif
#' @param text Free text searched in names, authors and titles, e.g.
#'   `"aspirin"`, `"quartz"`.
#' @param formula Hill formula with spaces, e.g. `"C9 H8 O4"`.
#' @param elements Element symbols that must all be present, e.g.
#'   `c("Si", "O")` (at most 8).
#' @param strict With `elements`: `TRUE` for no other elements.
#' @param max Maximum number of entries returned.
#' @export
cod_search <- function(text = NULL, formula = NULL, elements = NULL, strict = FALSE,
                       max = 100) {
  q <- list(format = "json")
  if (!is.null(text)) q$text <- text
  if (!is.null(formula)) q$formula <- formula
  if (length(elements)) {
    if (length(elements) > 8) stop("cod_search: at most 8 elements.", call. = FALSE)
    for (k in seq_along(elements)) q[[paste0("el", k)]] <- .normalise_symbol(elements[k])
    if (strict) q$strictmax <- length(elements)
  }
  if (length(q) == 1) stop("cod_search: give text, formula or elements.", call. = FALSE)
  j <- jsonlite::fromJSON(.rest_get("https://www.crystallography.net/cod/result", "COD", q),
                          simplifyVector = TRUE)
  cols <- c("file", "formula", "mineral", "commonname", "chemname", "sg", "sgNumber", "a", "b",
            "c", "alpha", "beta", "gamma", "vol", "Z", "celltemp", "year", "doi", "title")
  if (!length(j)) {
    return(as.data.frame(stats::setNames(replicate(length(cols), character(), simplify = FALSE),
                                         cols), stringsAsFactors = FALSE))
  }
  j <- as.data.frame(j, stringsAsFactors = FALSE)
  for (k in setdiff(cols, names(j))) j[[k]] <- NA
  out <- j[seq_len(min(nrow(j), max)), cols, drop = FALSE]
  out$formula <- trimws(gsub("^-\\s*|\\s*-$", "", out$formula))
  for (k in c("a", "b", "c", "alpha", "beta", "gamma", "vol", "celltemp")) {
    out[[k]] <- suppressWarnings(as.numeric(out[[k]]))
  }
  for (k in c("sgNumber", "Z", "year")) out[[k]] <- suppressWarnings(as.integer(out[[k]]))
  rownames(out) <- NULL
  out
}

#' NGLVieweR widget for crystal structures
#'
#' Shows a crystal from [read_cif()] or [cod_crystal()], or a PySCF `Cell`
#' ([pyscf_cell()]), with its unit cell (NGL's `"unitcell"` representation;
#' the structure is sent as PDB text with a CRYST1 record).
#'
#' The view works as in [NGLVieweR_mole()]: principal axes of the atoms,
#' three-quarter tilt, and a zoom that fills `fill` of the viewer with the
#' atoms and the cell, centred on them. For a supercell (`cells` in
#' [read_cif()]) the view is turned so that the unit cell (at the origin)
#' is on the side of the supercell nearer the viewer. NGL draws one unit
#' cell, not the supercell.
#'
#' Colours (`color`):
#' * `"auto"` (default): `"molecule"` for molecular crystals,
#'   `"sublattice"` for networks of one element (graphite, diamond),
#'   `"element"` otherwise (quartz, salts).
#' * `"molecule"`: element colours, with the carbon colour alternating
#'   between symmetry-equivalent molecules of the cell (the same pattern in
#'   every cell; palette `palette`).
#' * `"sublattice"`: the two sublattices of a bipartite network (each bond
#'   joins the two), e.g. the A and B sites of the graphite layers or the two
#'   face-centred lattices of diamond; `"element"` if the network is not
#'   bipartite.
#' * `"site"`: one colour per crystallographic site (atom label).
#' * any NGL colour scheme, e.g. `"element"`, `"residueindex"`.
#'
#' With `boundary = TRUE`, crystals without whole molecules (networks,
#' `expand = "cell"`) also show the periodic images of atoms on the faces,
#' edges and corners of the cell (or supercell), e.g. the 27 ions of the
#' familiar rock-salt cube. These are drawn only; the data are unchanged.
#'
#' @param x A crystal (an `ouroboros_molecule` with a `cell` attribute), a
#'   PySCF `Cell`, or a CIF file or text.
#' @param representation NGL representation of the atoms.
#' @param param NGL parameters of `representation`.
#' @param unitcell Draw the unit cell.
#' @param unitcell_param NGL parameters of the unit cell, e.g.
#'   `list(radiusSize = 0.08, colorValue = "black")`.
#' @param color Colour scheme (see above).
#' @param palette Colours used by `"molecule"`, `"sublattice"` and `"site"`.
#' @param boundary Show the images of atoms on the cell faces (networks).
#' @param bond_orders Show double and triple bonds in molecular crystals:
#'   bond orders are assigned per molecule with [guess_bond_orders()] (needs
#'   RDKit; skipped without it, for networks and for molecules RDKit cannot
#'   assign). `FALSE` draws single bonds only.
#' @param highlight Rows of atoms drawn as larger spheres (spacefill,
#'   covalent radii x 0.9) over the representation. `NULL`: the dopants of
#'   [dope_crystal()], if any.
#' @param highlight_param NGL parameters of the highlight representation.
#' @inheritParams NGLVieweR_mole
#' @return An NGLVieweR widget.
#' @seealso [read_cif()], [NGLVieweR_mole()], [dope_crystal()].
#' @examples
#' \dontrun{
#' f <- system.file("extdata", "cod", "1516479.cif", package = "Ouroboros")
#' NGLVieweR_crystal(read_cif(f))
#' NGLVieweR_crystal(read_cif(f, cells = c(2, 2, 1)), color = "element")
#' g <- system.file("extdata", "cod", "9011577.cif", package = "Ouroboros")
#' NGLVieweR_crystal(read_cif(g, expand = "cell", cells = c(3, 3, 2)))
#' }
#' @export
NGLVieweR_crystal <- function(x, representation = "ball+stick", param = list(),
                              unitcell = TRUE, unitcell_param = list(), color = "auto",
                              palette = .crystal_palette, boundary = TRUE, bond_orders = TRUE,
                              highlight = NULL, highlight_param = list(),
                              orient = TRUE, rotate = NULL,
                              view = getOption("Ouroboros.view", "three-quarter"),
                              tilt = "auto", fill = getOption("Ouroboros.fill", 0.9),
                              width = NULL, height = NULL, elementId = NULL,
                              material = "default") {
  m <- if (is.character(x)) suppressMessages(read_cif(x)) else as_molecule(x)
  ce <- attr(m, "cell")
  if (is.null(ce)) stop("NGLVieweR_crystal: no unit cell; read the CIF with read_cif().",
                        call. = FALSE)
  cells <- ce$cells %||% c(1L, 1L, 1L)
  molecular <- !is.null(m$molecule) && !isTRUE(ce$network)
  if (isTRUE(bond_orders) && molecular && is.null(attr(m, "bonds")) && isTRUE(.has_rdkit())) {
    m <- guess_bond_orders(m, by = m$molecule, quiet = TRUE)
  }
  L <- ce$vectors
  Ls <- L * cells
  if (color == "auto") {
    color <- if (molecular) "molecule"
             else if (length(unique(m$symbol)) == 1 && nrow(m) > 1) "sublattice" else "element"
  }
  # colour groups on the atoms of the crystal (before boundary images)
  grp <- switch(color,
    molecule = if (!is.null(m$molecule)) {
      (m$molecule - 1L) %% (ce$molecules_per_cell %||% max(m$molecule)) + 1L
    },
    sublattice = .crystal_sublattice(m, Ls),
    site = match(m$label, unique(m$label)),
    NULL)
  if (color == "sublattice" && is.null(grp)) color <- "element"
  # periodic images on the cell faces (networks, cell content)
  if (is.null(highlight)) highlight <- attr(m, "properties")$dopants$row
  src <- seq_len(nrow(m))
  if (isTRUE(boundary) && !molecular) {
    b <- .crystal_boundary(m, Ls)
    if (!is.null(grp)) grp <- grp[b$source]
    m <- b$molecule
    src <- b$source
  }
  hl <- which(src %in% highlight)
  if (!is.null(grp) && color != "molecule") m$bfactor <- grp
  w <- NGLVieweR::NGLVieweR(write_pdb(m), format = "pdb", width = width, height = height,
                            elementId = elementId)
  w <- .with_hook(w)
  corners <- as.matrix(expand.grid(0:1, 0:1, 0:1)) %*% L
  box <- as.matrix(expand.grid(0:1, 0:1, 0:1)) %*% Ls
  if (isTRUE(orient) && any(cells > 1) && is.null(rotate)) {
    v <- .view_compute(as.matrix(m[c("x", "y", "z")]), list(), list(box), TRUE, view, tilt,
                       NULL, fill)
    if (!is.null(v$basis)) {
      # NGL's camera sits on the negative z axis (cameraZ = -80) and looks
      # along +z, so a larger view-z is farther away: turn when the unit
      # cell's centre lies deeper than the supercell's centre
      e3 <- matrix(v$basis, 4)[1:3, 3]
      if (sum(colMeans(corners) * e3) > sum(colMeans(box) * e3)) rotate <- c(0, 180, 0)
    }
  }
  w <- .view_setup(w, m, orient, rotate, view, tilt, fill)
  w <- .view_add_extra(w, "unitcell", if (unitcell) box)
  w <- .finalise_view(w)
  base <- .with_material(param, material)
  if (is.null(grp)) {
    w <- NGLVieweR::addRepresentation(w, representation,
                                      param = utils::modifyList(list(colorScheme = color), base))
  } else if (color == "molecule") {
    # one representation per molecule class: bonds stay within molecules
    pal <- rep_len(palette, max(grp))
    for (k in sort(unique(grp))) {
      sele <- paste0("@", paste(which(grp == k) - 1L, collapse = ","))
      w <- NGLVieweR::addRepresentation(w, representation, param = utils::modifyList(
        list(colorScheme = "element", colorValue = pal[k], sele = sele), base))
    }
  } else {
    # one representation for all atoms, so that bonds between groups (every
    # bond of a sublattice colouring) are drawn; groups via the B-factor field
    k <- max(grp)
    pal <- rep_len(palette, k)
    cp <- if (k == 1) list(colorScheme = "uniform", colorValue = pal[1])
          else list(colorScheme = "bfactor", colorScale = I(pal), colorDomain = I(c(1, k)))
    w <- NGLVieweR::addRepresentation(w, representation, param = utils::modifyList(cp, base))
  }
  if (length(hl)) {
    # highlighted atoms (dopants) as larger spheres over the representation
    w <- NGLVieweR::addRepresentation(w, "spacefill", param = utils::modifyList(utils::modifyList(
      list(sele = paste0("@", paste(hl - 1L, collapse = ",")), colorScheme = "element",
           radiusType = "covalent", radiusScale = 0.9), base), highlight_param))
  }
  if (unitcell) {
    w <- NGLVieweR::addRepresentation(w, "unitcell", param = utils::modifyList(
      list(colorValue = "#404040", radiusSize = 0.05), unitcell_param))
  }
  w
}

# Carbon / group colours of NGLVieweR_crystal(): NGL's carbon grey first,
# then colours apart from the element colours of O (red), N (blue), H (white)
.crystal_palette <- c("#909090", "#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#F0E442",
                      "#8C6BB1", "#A6761D")

# Two-colouring of the periodic bond graph (NULL if not bipartite or no bonds)
.crystal_sublattice <- function(m, Ls, tolerance = 1.2) {
  f <- as.matrix(m[c("x", "y", "z")]) %*% solve(Ls)
  E <- .periodic_edges(f, m$symbol, Ls, tolerance)
  if (!nrow(E)) return(NULL)
  n <- nrow(m)
  adj <- split(E[, 2], factor(E[, 1], levels = seq_len(n)))
  col <- integer(n)
  first <- unique(m$label)[1]
  roots <- c(which(m$label == first), seq_len(n))
  for (r in roots) {
    if (col[r]) next
    col[r] <- 1L
    queue <- r
    while (length(queue)) {
      i <- queue[1]; queue <- queue[-1]
      for (j in adj[[i]]) {
        if (!col[j]) { col[j] <- 3L - col[i]; queue <- c(queue, j) }
        else if (col[j] == col[i]) return(NULL)
      }
    }
  }
  col
}

# Atoms plus their periodic images on the faces, edges and corners of the
# (super)cell, for display; $source maps rows to the original atoms
.crystal_boundary <- function(m, Ls, tol = 1e-3) {
  f <- as.matrix(m[c("x", "y", "z")]) %*% solve(Ls)
  f <- f - floor(f + tol)
  shifts <- as.matrix(expand.grid(0:1, 0:1, 0:1))[-1, , drop = FALSE]
  src <- seq_len(nrow(m))
  add <- list()
  for (k in seq_len(nrow(shifts))) {
    s <- shifts[k, ]
    on <- apply(abs(f[, s == 1, drop = FALSE]) < tol, 1, all)
    if (any(on)) add[[length(add) + 1]] <- cbind(which(on), matrix(s, sum(on), 3, byrow = TRUE))
  }
  if (!length(add)) return(list(molecule = m, source = src))
  A <- do.call(rbind, add)
  fx <- rbind(f, f[A[, 1], , drop = FALSE] + A[, 2:4, drop = FALSE])
  X <- fx %*% Ls
  idx <- c(src, A[, 1])
  out <- m[idx, ]
  out$x <- X[, 1]; out$y <- X[, 2]; out$z <- X[, 3]
  for (a in c("title", "cell", "properties")) attr(out, a) <- attr(m, a)
  attr(out, "bonds") <- NULL
  rownames(out) <- NULL
  list(molecule = out, source = idx)
}

#' PySCF periodic cells from crystals
#'
#' `pyscf_cell()` builds a PySCF periodic `Cell` (`pyscf.pbc.gto.Cell`, via
#' 'RPySCF') from a crystal read with [read_cif()] or [cod_crystal()]: the
#' atoms of the unit cell (or of the supercell, with `cells` in
#' [read_cif()]) and the lattice vectors. Molecules that `read_cif()` has
#' joined across the cell faces are fine, since PySCF treats atoms modulo the
#' lattice. The default basis and pseudopotential are PySCF's usual starting
#' point for periodic DFT (GTH, valence only); use e.g. `basis = "gth-dzvp"`
#' for production. Run SCF with `RPySCF::pbc_dft_RKS()` or
#' `pyscf_import("pbc.dft")$RKS(cell)`, with k-points from
#' `cell$make_kpts(c(n1, n2, n3))`.
#'
#' `as_molecule()` on a PySCF `Cell` returns the atoms with the attribute
#' `cell` (from `cell$lattice_vectors()`), so [NGLVieweR_crystal()] shows a
#' PySCF cell directly.
#'
#' @param x A crystal (an `ouroboros_molecule` with a `cell` attribute,
#'   `expand = "molecules"` or `"cell"`), or a CIF file or text.
#' @param basis,pseudo Basis set and pseudopotential (PySCF names).
#' @param charge Total charge; defaults to the sum of the formal charges.
#' @param ... Further `Cell` attributes for `pyscf.pbc.gto.M()`, e.g.
#'   `verbose = 0L`, `mesh = c(25L, 25L, 25L)`, `spin`, `ke_cutoff`.
#' @return A built PySCF `Cell`.
#' @seealso [read_cif()], [NGLVieweR_crystal()], [pubchem_mole()].
#' @examples
#' \dontrun{
#' f <- system.file("extdata", "cod", "9011997.cif", package = "Ouroboros")
#' cell <- pyscf_cell(read_cif(f, expand = "cell"), verbose = 0L)  # diamond, 8 atoms
#' mf <- RPySCF::pyscf_import("pbc.dft")$RKS(cell, xc = "lda,vwn")
#' mf$kernel()
#' NGLVieweR_crystal(cell)
#' }
#' @export
pyscf_cell <- function(x, basis = "gth-szv", pseudo = "gth-pade", charge = NULL, ...) {
  .need_rpyscf()
  m <- if (is.character(x)) suppressMessages(read_cif(x, expand = "cell")) else as_molecule(x)
  ce <- attr(m, "cell")
  if (is.null(ce)) stop("pyscf_cell: no unit cell; read the CIF with read_cif().", call. = FALSE)
  if (identical(ce$expand, "asymmetric")) {
    stop("pyscf_cell: the asymmetric unit is not the cell content; use read_cif() with ",
         "expand = \"cell\" or \"molecules\".", call. = FALSE)
  }
  if (!is.null(m$occupancy) && any(m$occupancy < 1)) {
    stop("pyscf_cell: the crystal has partly occupied (disordered) sites; keep one ",
         "disorder group (read_cif(disorder = \"first\")) and set occupancy to 1.",
         call. = FALSE)
  }
  L <- ce$vectors * (ce$cells %||% c(1L, 1L, 1L))
  if (is.null(charge)) charge <- sum(m$formal_charge)
  RPySCF::pbc_M(atom = as_atom(m), a = L, basis = basis, pseudo = pseudo,
                charge = as.integer(charge), unit = "Angstrom", ...)
}

#' @rdname pyscf_cell
#' @method as_molecule pyscf.pbc.gto.cell.Cell
#' @export
as_molecule.pyscf.pbc.gto.cell.Cell <- function(x, ...) {
  ids <- seq_len(x$natm) - 1L
  xyz <- matrix(x$atom_coords(), ncol = 3) * .bohr
  sym <- vapply(ids, function(i) x$atom_pure_symbol(i), "")
  lab <- vapply(ids, function(i) x$atom_symbol(i), "")
  m <- molecule(sym, xyz[, 1], xyz[, 2], xyz[, 3], label = lab, title = "PySCF cell")
  L <- matrix(x$lattice_vectors(), 3, 3) * .bohr
  len <- sqrt(rowSums(L^2))
  ang <- function(i, j) acos(sum(L[i, ] * L[j, ]) / (len[i] * len[j])) * 180 / pi
  attr(m, "cell") <- list(a = len[1], b = len[2], c = len[3], alpha = ang(2, 3),
                          beta = ang(1, 3), gamma = ang(1, 2), volume = abs(det(L)),
                          vectors = L, spacegroup = "P 1", spacegroup_number = 1L, hall = NULL,
                          symops = "x,y,z", expand = "cell", cells = c(1L, 1L, 1L),
                          network = NA)
  m
}

#' Primitive cell of a centred crystal
#'
#' Reduces the conventional cell of a centred lattice (F, I, A, B, C, or R
#' in hexagonal axes) to a primitive cell: one lattice point, a quarter of
#' the atoms of an F cell, half of an I or C cell, a third of an R cell. A
#' primitive (P) cell is returned unchanged. Periodic calculations need
#' fewer atoms in the primitive cell (e.g. 2 instead of 8 for diamond or
#' silicon, 1 instead of 4 for gold), with the same k-point density from a
#' finer k-point mesh.
#'
#' The primitive vectors are the usual ones (F: (b+c)/2, (a+c)/2, (a+b)/2;
#' I: (-a+b+c)/2, (a-b+c)/2, (a+b-c)/2; C: (a-b)/2, (a+b)/2, c; R obverse:
#' (2a+b+c)/3, (-a+b+c)/3, (-a-2b+c)/3). The atoms are put into the new cell
#' and copies closer than `tolerance` are merged. The result is turned into
#' the PDB orientation (a along x, b in the xy plane), as from [read_cif()].
#' The `cell` attribute keeps the space group symbol and gets
#' `primitive = TRUE`; its symmetry operators are no longer those of the
#' symbol, so `symops` is just `"x,y,z"`.
#'
#' @param x A crystal from [read_cif()] with `expand = "cell"` (or
#'   `"molecules"`) and one cell (`cells = 1`).
#' @param tolerance Distance (Angstrom) below which two atoms are the same.
#' @return The crystal in its primitive cell (an `ouroboros_molecule` with a
#'   `cell` attribute). The `molecule` column is dropped, since molecules can
#'   be cut by the primitive cell.
#' @seealso [read_cif()], [pyscf_cell()], [dope_crystal()].
#' @examples
#' f <- system.file("extdata", "cod", "9011997.cif", package = "Ouroboros")
#' d <- primitive_cell(read_cif(f, expand = "cell"))   # diamond: 8 -> 2 atoms
#' nrow(d)
#' attr(d, "cell")[c("a", "b", "c", "alpha", "beta", "gamma")]
#' @export
primitive_cell <- function(x, tolerance = 0.01) {
  m <- if (is.character(x)) suppressMessages(read_cif(x, expand = "cell")) else as_molecule(x)
  ce <- attr(m, "cell")
  if (is.null(ce)) stop("primitive_cell: no unit cell; read the CIF with read_cif().", call. = FALSE)
  if (identical(ce$expand, "asymmetric")) {
    stop("primitive_cell: give the cell content (read_cif(expand = \"cell\")).", call. = FALSE)
  }
  if (any((ce$cells %||% 1L) > 1)) {
    stop("primitive_cell: give one unit cell (read_cif(cells = 1)).", call. = FALSE)
  }
  centring <- toupper(substr(gsub("\\s", "", ce$spacegroup %||% "P"), 1, 1))
  hexagonal <- abs(ce$gamma - 120) < 1e-3 && abs(ce$alpha - 90) < 1e-3
  Tm <- switch(centring,
    P = return(m),
    F = rbind(c(0, 1, 1), c(1, 0, 1), c(1, 1, 0)) / 2,
    I = rbind(c(-1, 1, 1), c(1, -1, 1), c(1, 1, -1)) / 2,
    C = rbind(c(1, -1, 0), c(1, 1, 0), c(0, 0, 2)) / 2,
    A = rbind(c(2, 0, 0), c(0, 1, -1), c(0, 1, 1)) / 2,
    B = rbind(c(1, 0, -1), c(0, 2, 0), c(1, 0, 1)) / 2,
    R = if (hexagonal) rbind(c(2, 1, 1), c(-1, 1, 1), c(-1, -2, 1)) / 3 else return(m),
    stop("primitive_cell: unknown lattice centring '", centring, "'.", call. = FALSE))
  L <- ce$vectors
  Lp <- Tm %*% L
  X <- as.matrix(m[c("x", "y", "z")])
  f <- X %*% solve(Lp)
  f <- f - floor(f + 1e-6)
  keep <- integer(0)
  for (i in seq_len(nrow(f))) {
    dup <- FALSE
    for (j in keep) {
      if (m$symbol[j] != m$symbol[i]) next
      d <- f[i, ] - f[j, ]
      d <- d - round(d)
      if (sqrt(sum((d %*% Lp)^2)) < tolerance) { dup <- TRUE; break }
    }
    if (!dup) keep <- c(keep, i)
  }
  ratio <- abs(det(L) / det(Lp))
  if (abs(nrow(m) / ratio - length(keep)) > 1e-6) {
    warning("primitive_cell: ", length(keep), " atoms kept, expected ", nrow(m) / ratio,
            "; check the cell content.", call. = FALSE)
  }
  len <- sqrt(rowSums(Lp^2))
  ang <- function(i, j) acos(sum(Lp[i, ] * Lp[j, ]) / (len[i] * len[j])) * 180 / pi
  par <- c(len, ang(2, 3), ang(1, 3), ang(1, 2))
  Ln <- .cell_vectors(par)
  Xn <- f[keep, , drop = FALSE] %*% Ln
  out <- m[keep, ]
  out$x <- Xn[, 1]; out$y <- Xn[, 2]; out$z <- Xn[, 3]
  out$molecule <- NULL
  rownames(out) <- NULL
  for (a in c("title", "properties")) attr(out, a) <- attr(m, a)
  attr(out, "bonds") <- NULL
  ce2 <- ce
  ce2[c("a", "b", "c", "alpha", "beta", "gamma")] <- as.list(par)
  ce2$volume <- abs(det(Ln))
  ce2$vectors <- Ln
  ce2$symops <- "x,y,z"
  ce2$expand <- "cell"
  ce2$molecules_per_cell <- NULL
  ce2$primitive <- TRUE
  attr(out, "cell") <- ce2
  out
}

#' Substitutional dopants in a crystal
#'
#' Replaces atoms of a crystal (usually a supercell) by dopant atoms, e.g.
#' phosphorus (n-type) or boron (p-type) in silicon. By default one host
#' atom, the one nearest the centre of the (super)cell, is replaced, so the
#' dopant is in the middle of the picture. One dopant in a 2 x 2 x 2
#' supercell of silicon (64 atoms) is 1.6 at.%, about 8e20 dopants per
#' cm^3, i.e. very heavy (degenerate) doping; larger supercells give lower
#' concentrations.
#'
#' @param x A crystal from [read_cif()] (with `cells` for a supercell).
#' @param dopant Element symbol of the dopant (recycled over `sites`).
#' @param sites Rows of the atoms to replace. `NULL`: one atom of `host`
#'   (or of any element) nearest the centre of the (super)cell.
#' @param host Element symbol of the atoms that may be replaced (`NULL`:
#'   any).
#' @return The crystal with the dopants. The `properties` attribute gets
#'   `dopants` (a data frame of row, host and dopant), the formula and the
#'   title are updated. [NGLVieweR_crystal()] shows the dopants as larger
#'   spheres.
#' @seealso [read_cif()], [NGLVieweR_crystal()], [primitive_cell()].
#' @examples
#' f <- system.file("extdata", "cod", "9011997.cif", package = "Ouroboros")
#' bn <- dope_crystal(read_cif(f, expand = "cell", cells = c(2, 2, 2)), "B")
#' table(bn$symbol)
#' @export
dope_crystal <- function(x, dopant, sites = NULL, host = NULL) {
  m <- if (is.character(x)) suppressMessages(read_cif(x, expand = "cell")) else as_molecule(x)
  ce <- attr(m, "cell")
  if (is.null(ce)) stop("dope_crystal: no unit cell; read the CIF with read_cif().", call. = FALSE)
  dopant <- as.character(dopant)
  if (!length(dopant) || !all(dopant %in% .element_symbols)) {
    stop("dope_crystal: unknown dopant element.", call. = FALSE)
  }
  if (is.null(sites)) {
    cand <- if (is.null(host)) seq_len(nrow(m)) else which(m$symbol == host)
    if (!length(cand)) stop("dope_crystal: no ", host, " atoms in the crystal.", call. = FALSE)
    centre <- colSums(ce$vectors * (ce$cells %||% c(1L, 1L, 1L))) / 2
    X <- as.matrix(m[cand, c("x", "y", "z")])
    sites <- cand[which.min(rowSums(sweep(X, 2, centre)^2))]
  }
  sites <- as.integer(sites)
  if (any(is.na(sites) | sites < 1 | sites > nrow(m)) || anyDuplicated(sites)) {
    stop("dope_crystal: 'sites' must be distinct rows of the crystal.", call. = FALSE)
  }
  dopant <- rep_len(dopant, length(sites))
  old <- m$symbol[sites]
  m$symbol[sites] <- dopant
  if (!is.null(m$label)) m$label[sites] <- dopant
  p <- attr(m, "properties") %||% list()
  p$dopants <- rbind(p$dopants, data.frame(row = sites, host = old, dopant = dopant))
  p$formula <- .hill_formula(m$symbol)
  attr(m, "properties") <- p
  t <- attr(m, "title") %||% ""
  attr(m, "title") <- paste0(t, if (nzchar(t)) ", ", paste(unique(dopant), collapse = ", "),
                             "-doped")
  m
}

#' Supercell of a crystal
#'
#' Repeats a crystal's cell `cells` times along its three cell vectors, as
#' `read_cif(cells = )` does for a CIF, but for any cell, e.g. a primitive
#' cell from [primitive_cell()]. The `cell` attribute keeps the unit cell
#' and gets `cells`, so [pyscf_cell()] builds the supercell and
#' [NGLVieweR_crystal()] draws the unit cell inside it.
#'
#' @param x A crystal (an `ouroboros_molecule` with a `cell` attribute and
#'   one cell).
#' @param cells Number of cells along the three cell vectors (recycled).
#' @return The supercell. A `molecule` column is renumbered per copy.
#' @seealso [primitive_cell()], [dope_crystal()].
#' @examples
#' f <- system.file("extdata", "cod", "9011998.cif", package = "Ouroboros")
#' si16 <- supercell(primitive_cell(read_cif(f, expand = "cell")), 2)
#' nrow(si16)
#' @export
supercell <- function(x, cells) {
  m <- as_molecule(x)
  ce <- attr(m, "cell")
  if (is.null(ce)) stop("supercell: no unit cell.", call. = FALSE)
  if (any((ce$cells %||% 1L) > 1)) stop("supercell: the crystal is a supercell already.", call. = FALSE)
  cells <- rep_len(as.integer(cells), 3)
  if (any(is.na(cells) | cells < 1)) stop("supercell: 'cells' must be positive.", call. = FALSE)
  sh <- as.matrix(expand.grid(0:(cells[1] - 1), 0:(cells[2] - 1), 0:(cells[3] - 1)))
  n0 <- nrow(m)
  out <- m[rep(seq_len(n0), nrow(sh)), ]
  d <- (sh %*% ce$vectors)[rep(seq_len(nrow(sh)), each = n0), , drop = FALSE]
  out$x <- out$x + d[, 1]; out$y <- out$y + d[, 2]; out$z <- out$z + d[, 3]
  if (!is.null(m$molecule)) {
    out$molecule <- m$molecule + rep(seq_len(nrow(sh)) - 1L, each = n0) * max(m$molecule)
  }
  rownames(out) <- NULL
  for (a in c("title", "properties")) attr(out, a) <- attr(m, a)
  attr(out, "bonds") <- NULL
  ce$cells <- cells
  attr(out, "cell") <- ce
  out
}

#' Scale a crystal uniformly
#'
#' Multiplies the cell vectors and all atom positions by one factor (a
#' uniform strain that keeps the fractional coordinates), e.g. for the
#' points of an equation of state ([eos_fit()]).
#'
#' @param x A crystal (an `ouroboros_molecule` with a `cell` attribute).
#' @param factor Factor for the lengths (lattice constants).
#' @param volume Instead of `factor`: the new volume of the (super)cell
#'   (Angstrom^3).
#' @return The scaled crystal.
#' @seealso [eos_fit()], [primitive_cell()].
#' @examples
#' f <- system.file("extdata", "cod", "9011998.cif", package = "Ouroboros")
#' si <- primitive_cell(read_cif(f, expand = "cell"))
#' attr(scale_cell(si, 1.01), "cell")$a / attr(si, "cell")$a
#' @export
scale_cell <- function(x, factor = NULL, volume = NULL) {
  m <- as_molecule(x)
  ce <- attr(m, "cell")
  if (is.null(ce)) stop("scale_cell: no unit cell.", call. = FALSE)
  if (is.null(factor) == is.null(volume)) {
    stop("scale_cell: give either 'factor' or 'volume'.", call. = FALSE)
  }
  if (!is.null(volume)) factor <- (volume / (ce$volume * prod(ce$cells %||% 1L)))^(1/3)
  m$x <- m$x * factor; m$y <- m$y * factor; m$z <- m$z * factor
  ce$a <- ce$a * factor; ce$b <- ce$b * factor; ce$c <- ce$c * factor
  ce$volume <- ce$volume * factor^3
  ce$vectors <- ce$vectors * factor
  attr(m, "cell") <- ce
  m
}

# PySCF's Bohr radius in Angstrom (pyscf.lib.param.BOHR)
.bohr <- 0.52917721092

# Symmetry operators from the Hall or Hermann-Mauguin symbol with spglib
.symops_spglib <- function(hall, hm) {
  if (!requireNamespace("reticulate", quietly = TRUE) ||
      !isTRUE(reticulate::py_module_available("spglib"))) {
    stop("read_cif: the file has no symmetry operators, only the space group ",
         hm %||% hall, ". Generating them needs the Python package 'spglib' ",
         "(pip install spglib), or use expand = \"asymmetric\".", call. = FALSE)
  }
  sp <- reticulate::import("spglib", convert = TRUE)
  norm <- function(s) toupper(gsub("[[:space:]_]", "", s %||% ""))
  hit <- NA_integer_
  for (h in 1:530) {
    t <- sp$get_spacegroup_type(h)
    if (!is.null(hall) && norm(t$hall_symbol) == norm(hall)) { hit <- h; break }
    if (is.na(hit) && is.null(hall) && !is.null(hm)) {
      q <- norm(sub(":.*$", "", hm))
      ch <- toupper(sub("^[^:]*:?", "", hm))
      if (q %in% norm(c(t$international_full, t$international_short, t$international)) &&
          (!nzchar(ch) || toupper(t$choice) == ch)) hit <- h
    }
    if (!is.na(hit) && is.null(hall)) break
  }
  if (is.na(hit)) {
    stop("read_cif: spglib does not know the space group ", hall %||% hm, ".", call. = FALSE)
  }
  s <- sp$get_symmetry_from_database(hit)
  R <- s$rotations
  tr <- s$translations
  vapply(seq_len(dim(R)[1]), function(k) .symop_string(R[k, , ], tr[k, ]), "")
}

# "x,y,z"-style operator from a rotation matrix and translation
.symop_string <- function(R, t) {
  v <- c("x", "y", "z")
  frac <- function(q) {
    q <- q - floor(q + 1e-8)
    if (abs(q) < 1e-8) return("")
    for (d in c(2, 3, 4, 6, 8, 12)) if (abs(q * d - round(q * d)) < 1e-6) {
      return(paste0("+", round(q * d), "/", d))
    }
    sprintf("%+.6f", q)
  }
  paste(vapply(1:3, function(i) {
    terms <- paste0(ifelse(R[i, ] > 0, "+", "-"), ifelse(abs(R[i, ]) == 1, "", abs(R[i, ])), v)[R[i, ] != 0]
    e <- paste0(paste(terms, collapse = ""), frac(t[i]))
    sub("^\\+", "", e)
  }, ""), collapse = ",")
}

# ---- internals ---------------------------------------------------------------

# PDB CRYST1 record of a cell (used by write_pdb()): space group P 1 once the
# symmetry has been expanded, the real one for the asymmetric unit
.cryst1_record <- function(cell) {
  sg <- if (identical(cell$expand, "asymmetric") && !is.na(cell$spacegroup %||% NA)) {
    cell$spacegroup
  } else "P 1"
  sprintf("CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f %-11s%4d", cell$a, cell$b, cell$c,
          cell$alpha, cell$beta, cell$gamma, substr(sg, 1, 11), 1L)
}

# Cell vectors (rows a, b, c) from a, b, c, alpha, beta, gamma (PDB convention)
.cell_vectors <- function(p) {
  r <- p[4:6] * pi / 180
  ca <- cos(r[1]); cb <- cos(r[2]); cg <- cos(r[3]); sg <- sin(r[3])
  cy <- (ca - cb * cg) / sg
  rbind(c(p[1], 0, 0),
        c(p[2] * cg, p[2] * sg, 0),
        c(p[3] * cb, p[3] * cy, p[3] * sqrt(max(0, 1 - cb^2 - cy^2))))
}

# Symmetry operator "x,y,z" / "-y,x-y,z+1/3" / "1/2+x" as rotation and translation
.symop_parse <- function(op) {
  parts <- strsplit(gsub("\\s", "", tolower(op)), ",")[[1]]
  if (length(parts) != 3) stop("read_cif: cannot read the symmetry operator \"", op, "\".",
                               call. = FALSE)
  R <- matrix(0, 3, 3)
  t <- numeric(3)
  val <- function(s) {
    if (!nzchar(s) || s == "+") return(1)
    if (s == "-") return(-1)
    if (grepl("/", s)) {
      p <- as.numeric(strsplit(sub("^\\+", "", s), "/")[[1]])
      return(p[1] / p[2])
    }
    as.numeric(s)
  }
  for (k in 1:3) {
    e <- parts[k]
    if (!grepl("^[+-]", e)) e <- paste0("+", e)
    terms <- regmatches(e, gregexpr("[+-][^+-]+", e))[[1]]
    for (term in terms) {
      v <- regmatches(term, regexpr("[xyz]", term))
      if (length(v)) {
        coef <- sub("\\*?[xyz]\\*?", "", term)
        R[k, match(v, c("x", "y", "z"))] <- R[k, match(v, c("x", "y", "z"))] + val(coef)
      } else {
        t[k] <- t[k] + val(term)
      }
    }
  }
  if (anyNA(R) || anyNA(t)) stop("read_cif: cannot read the symmetry operator \"", op, "\".",
                                 call. = FALSE)
  list(R = R, t = t)
}

# Bonds to periodic images: rows (i, j, shift) with atom j + shift bonded to i
.periodic_edges <- function(f, sym, L, tolerance) {
  n <- nrow(f)
  rad <- .covalent_radius[sym]
  rad[is.na(rad)] <- 1.5
  X <- f %*% L
  shifts <- as.matrix(expand.grid(-1:1, -1:1, -1:1))
  cut <- outer(rad, rad, "+") * tolerance
  edges <- list()
  for (k in seq_len(nrow(shifts))) {
    Y <- X + matrix(drop(shifts[k, ] %*% L), n, 3, byrow = TRUE)
    d2 <- outer(rowSums(X^2), rowSums(Y^2), "+") - 2 * X %*% t(Y)
    hit <- which(d2 < cut^2 & d2 > 0.01, arr.ind = TRUE)
    if (nrow(hit)) edges[[length(edges) + 1]] <- cbind(hit, matrix(shifts[k, ], nrow(hit), 3,
                                                                    byrow = TRUE))
  }
  if (length(edges)) do.call(rbind, edges) else matrix(0L, 0, 5)
}

# Join molecules across the cell faces: bonds to periodic images, then a
# breadth-first walk that gives each atom an image shift. Components whose
# bonds close through a lattice translation are extended networks.
.unwrap_molecules <- function(f, sym, L, tolerance) {
  n <- nrow(f)
  E <- .periodic_edges(f, sym, L, tolerance)
  adj <- split(seq_len(nrow(E)), factor(E[, 1], levels = seq_len(n)))
  img <- matrix(NA_integer_, n, 3)
  comp <- integer(n)
  ext <- logical(n)
  nc <- 0L
  for (r in seq_len(n)) {
    if (comp[r]) next
    nc <- nc + 1L
    comp[r] <- nc
    img[r, ] <- 0L
    queue <- r
    bad <- FALSE
    while (length(queue)) {
      i <- queue[1]; queue <- queue[-1]
      for (e in adj[[i]]) {
        j <- E[e, 2]
        tj <- img[i, ] + E[e, 3:5]
        if (!comp[j]) {
          comp[j] <- nc; img[j, ] <- tj; queue <- c(queue, j)
        } else if (any(img[j, ] != tj)) {
          bad <- TRUE
        }
      }
    }
    if (bad) ext[comp == nc] <- TRUE
  }
  out <- f
  for (k in seq_len(nc)) {
    i <- which(comp == k)
    if (ext[i[1]]) next
    g <- f[i, , drop = FALSE] + img[i, , drop = FALSE]
    cen <- colMeans(g)
    out[i, ] <- g - matrix(floor(cen + 1e-6), length(i), 3, byrow = TRUE)
  }
  # number molecules in order of first atom; network atoms share one number
  list(f = out, molecule = match(comp, unique(comp)), network = any(ext), extended = ext)
}

# ---- CIF 1.1 parser -----------------------------------------------------------

# Tokens of a CIF file: quoted strings, text fields (;...;) and bare words;
# 'lit' marks quoted and text values, which are never keywords or tags
.cif_tokens <- function(lines) {
  n <- length(lines)
  text_start <- integer(); text_val <- character()
  inside <- logical(n)
  i <- 1L
  semi <- which(startsWith(lines, ";"))
  while (length(semi) && i <= n) {
    s <- semi[semi >= i][1]
    if (is.na(s)) break
    e <- semi[semi > s][1]
    if (is.na(e)) e <- n + 1L
    inside[s:min(e, n)] <- TRUE
    text_start <- c(text_start, s)
    text_val <- c(text_val, paste(c(substring(lines[s], 2),
                                    if (e - s > 1) lines[(s + 1):(e - 1)]), collapse = "\n"))
    i <- e + 1L
  }
  pat <- "'(?:[^']|'(?=\\S))*'(?=\\s|$)|\"(?:[^\"]|\"(?=\\S))*\"(?=\\s|$)|#.*$|\\S+"
  tok <- regmatches(lines, gregexpr(pat, lines, perl = TRUE))
  tok[inside] <- list(character())
  lit <- lapply(tok, function(t) grepl("^['\"]", t))
  val <- lapply(tok, function(t) ifelse(grepl("^['\"]", t), substr(t, 2, nchar(t) - 1), t))
  com <- lapply(tok, function(t) startsWith(t, "#") )
  for (k in seq_along(text_start)) {
    s <- text_start[k]
    val[[s]] <- text_val[k]; lit[[s]] <- TRUE; com[[s]] <- FALSE
  }
  v <- unlist(val); l <- unlist(lit); cm <- unlist(com)
  list(value = v[!cm], lit = l[!cm])
}

# Data blocks: list(name = list(items = named list, loops = list of data frames))
.cif_parse <- function(lines) {
  tk <- .cif_tokens(lines)
  v <- tk$value; lit <- tk$lit
  n <- length(v)
  lv <- tolower(v)
  blocks <- list()
  cur <- NULL; cur_name <- NULL
  flush <- function() if (!is.null(cur_name)) blocks[[cur_name]] <<- cur
  is_kw <- function(i) !lit[i] && (startsWith(lv[i], "_") || lv[i] == "loop_" ||
                                     startsWith(lv[i], "data_") || startsWith(lv[i], "save_") ||
                                     lv[i] == "global_")
  i <- 1L
  while (i <= n) {
    if (!lit[i] && startsWith(lv[i], "data_")) {
      flush()
      cur_name <- substring(v[i], 6)
      cur <- list(items = list(), loops = list())
      i <- i + 1L
    } else if (is.null(cur)) {
      i <- i + 1L
    } else if (!lit[i] && lv[i] == "loop_") {
      i <- i + 1L
      tags <- character()
      while (i <= n && !lit[i] && startsWith(lv[i], "_")) { tags <- c(tags, lv[i]); i <- i + 1L }
      j <- i
      while (j <= n && !is_kw(j)) j <- j + 1L
      vals <- if (j > i) v[i:(j - 1L)] else character()
      if (length(tags)) {
        nr <- length(vals) %/% length(tags)
        vals <- vals[seq_len(nr * length(tags))]
        df <- as.data.frame(matrix(vals, ncol = length(tags), byrow = TRUE),
                            stringsAsFactors = FALSE)
        names(df) <- tags
        cur$loops[[length(cur$loops) + 1L]] <- df
      }
      i <- j
    } else if (!lit[i] && startsWith(lv[i], "_")) {
      if (i < n && !is_kw(i + 1L)) {
        cur$items[[lv[i]]] <- v[i + 1L]
        i <- i + 2L
      } else {
        i <- i + 1L
      }
    } else {
      i <- i + 1L
    }
  }
  flush()
  blocks
}

.cif_item <- function(b, tag) {
  v <- b$items[[tolower(tag)]]
  if (is.null(v)) {
    lp <- .cif_loop(b, tag)
    if (!is.null(lp) && nrow(lp) == 1) v <- lp[[tolower(tag)]]
  }
  if (is.null(v) || v %in% c("?", ".")) NULL else v
}

.cif_loop <- function(b, tag) {
  tag <- tolower(tag)
  for (lp in b$loops) if (tag %in% names(lp)) return(lp)
  NULL
}
