#' Chemical components from the RCSB PDB
#'
#' `rcsb_chem_comp()` reads an entry of the wwPDB Chemical Component
#' Dictionary (CCD), the reference chemistry of every residue and ligand in
#' the PDB: atom names (as in PDB files), elements, formal charges, bond
#' orders, leaving atoms and ideal 3-D coordinates with hydrogens. The 20
#' standard amino acids are included in Ouroboros (CCD files, CC0); other
#' components are downloaded from <https://files.rcsb.org> and kept for the
#' session. `as_molecule()` gives the ideal geometry as a molecule.
#'
#' @param id A CCD identifier, e.g. `"BTN"` (biotin), `"HEM"`, `"ATP"`.
#' @return An `rcsb_chem_comp` list: `id`, `name`, `formula`, `atoms` (data
#'   frame `atom`, `element`, `charge`, `aromatic`, `leaving`, `x`, `y`, `z`
#'   (ideal coordinates)) and `bonds` (data frame `atom_1`, `atom_2`,
#'   `order`, `aromatic`).
#' @references J. D. Westbrook, C. Shao, Z. Feng, M. Zhuravleva, S. Velankar
#'   and J. Young, The chemical component dictionary: complete descriptions
#'   of constituent molecules in experimentally determined 3D macromolecules
#'   in the Protein Data Bank, Bioinformatics 31, 1274 (2015).
#'   \doi{10.1093/bioinformatics/btu789}
#' @examples
#' ala <- rcsb_chem_comp("ALA")
#' ala
#' as_molecule(ala)
#' @export
rcsb_chem_comp <- function(id) {
  id <- toupper(trimws(id))
  if (!grepl("^[A-Z0-9]{1,5}$", id)) stop("rcsb_chem_comp: invalid id \"", id, "\".", call. = FALSE)
  if (!is.null(.ccd_cache[[id]])) return(.ccd_cache[[id]])
  f <- system.file("extdata", "ccd", paste0(id, ".cif"), package = "Ouroboros")
  txt <- if (nzchar(f)) readLines(f, warn = FALSE) else {
    strsplit(.rest_get(sprintf("https://files.rcsb.org/ligands/download/%s.cif", id),
                       "RCSB PDB"), "\r?\n")[[1]]
  }
  cc <- .parse_chem_comp(txt)
  assign(id, cc, envir = .ccd_cache)
  cc
}

.ccd_cache <- new.env(parent = emptyenv())

#' @export
print.rcsb_chem_comp <- function(x, ...) {
  cat("<rcsb_chem_comp> ", x$id, ": ", x$name, " (", x$formula, "), ", nrow(x$atoms),
      " atoms, ", nrow(x$bonds), " bonds\n", sep = "")
  invisible(x)
}

#' @export
as_molecule.rcsb_chem_comp <- function(x, ...) {
  a <- x$atoms
  i <- match(x$bonds$atom_1, a$atom); j <- match(x$bonds$atom_2, a$atom)
  molecule(a$element, a$x, a$y, a$z, label = a$atom, formal_charge = a$charge,
           bonds = cbind(i, j, x$bonds$order), title = paste0(x$id, ": ", x$name))
}

.parse_chem_comp <- function(lines) {
  info <- .cif_category(lines, "chem_comp")
  at <- .cif_category(lines, "chem_comp_atom")
  if (is.null(at)) stop("rcsb_chem_comp: no atoms in the CCD entry.", call. = FALSE)
  bd <- .cif_category(lines, "chem_comp_bond")
  num <- function(v) suppressWarnings(as.numeric(v))
  xi <- num(at$pdbx_model_Cartn_x_ideal); yi <- num(at$pdbx_model_Cartn_y_ideal)
  zi <- num(at$pdbx_model_Cartn_z_ideal)
  if (anyNA(c(xi, yi, zi))) {
    xi <- num(at$model_Cartn_x); yi <- num(at$model_Cartn_y); zi <- num(at$model_Cartn_z)
  }
  atoms <- data.frame(atom = at$atom_id, element = .normalise_symbol(at$type_symbol),
                      charge = suppressWarnings(as.integer(at$charge)) %|na|% 0L,
                      aromatic = at$pdbx_aromatic_flag %in% "Y",
                      leaving = at$pdbx_leaving_atom_flag %in% "Y",
                      x = xi, y = yi, z = zi, stringsAsFactors = FALSE)
  bonds <- if (is.null(bd)) {
    data.frame(atom_1 = character(), atom_2 = character(), order = integer(),
               aromatic = logical())
  } else {
    data.frame(atom_1 = bd$atom_id_1, atom_2 = bd$atom_id_2,
               order = unname(c(SING = 1L, DOUB = 2L, TRIP = 3L, QUAD = 4L)[bd$value_order]) %|na|% 1L,
               aromatic = bd$pdbx_aromatic_flag %in% "Y", stringsAsFactors = FALSE)
  }
  structure(list(id = info$id %||% at$comp_id[1], name = info$name %||% "",
                 formula = info$formula %||% "", atoms = atoms, bonds = bonds),
            class = "rcsb_chem_comp")
}

#' Extract a binding site for quantum chemistry
#'
#' `binding_site()` cuts a ligand and the residues around it out of a
#' protein structure and makes it ready for a calculation: hydrogens are
#' added, protonation states are set, cut bonds are capped, and bond orders
#' and formal charges are known, so the net charge is defined. The result is
#' an `ouroboros_molecule` (and `ouroboros_site`); pass it to PySCF with
#' `as_atom()` and `charge = attr(site, "charge")`, or show it with
#' [NGLVieweR_mole()], or in the protein with [addBindingSite()].
#'
#' How it works:
#'
#' * Residues with a heavy atom within `cutoff` of a ligand heavy atom are
#'   kept whole (plus those in `residues`).
#' * Chemistry comes from the Chemical Component Dictionary
#'   ([rcsb_chem_comp()]): hydrogens are placed by superposing, for each
#'   hydrogen, the template fragment around its parent atom onto the crystal
#'   atoms; hydrogens already in the structure are replaced.
#' * Protonation (`protonation = "pH7"`): Asp, Glu, C-termini and carboxylic
#'   acids of the ligand are deprotonated; Lys and Arg are protonated; His
#'   is neutral: by default (`histidine = "auto"`) with H on ND1 (HID) when
#'   ND1, but not NE2, has an oxygen acceptor within 3.2 Angstrom, else on
#'   NE2 (HIE); `"HIE"`, `"HID"` and `"HIP"` (both) set it. Cys in disulfides
#'   loses HG. `"ccd"` keeps the CCD forms (neutral acids, charged His).
#' * Covalent bonds between residues are found from the distances (peptide
#'   bonds, disulfides, ligands bonded to the protein such as the GFP
#'   chromophore). A bond to a residue that is not kept is replaced by a
#'   bond to hydrogen along it (hydrogen link atoms; C-H 1.09, N-H 1.01
#'   Angstrom), so cut backbone ends are NH2 and CHO groups; the template's
#'   leaving atoms at that position are dropped. Template atoms missing in
#'   the structure (a C-terminal OXT, truncated side chains) are also
#'   replaced by hydrogens. Chain termini are therefore neutral (NH2), and a
#'   C-terminus with OXT is a carboxylate.
#' * With `cap = "CH3"`, a peptide bond to a residue that is not kept is
#'   not cut: the neighbouring backbone atoms are added instead (C, O and CA
#'   before the cut, N and CA after it), and their CA is capped with
#'   hydrogens, giving acetyl and N-methylamide groups (`part = "cap"`).
#'   This is the usual choice for a QM region: a hydrogen on the carbonyl C
#'   makes an aldehyde, whose low-lying pi* orbital can give spurious
#'   charge-transfer states (e.g. for the GFP chromophore).
#' * Hydrogens of rotatable terminal groups (OH, SH, NH3+, CH3) start at
#'   the template torsions and are then turned in 10-degree steps to the best
#'   score: a reward for hydrogen bonds from polar hydrogens to O (and to
#'   unprotonated N) atoms, also of the surrounding protein, and penalties
#'   for H...H closer than 1.9 and H...heavy atom closer than 2.3 Angstrom
#'   (`optimise_h`). Amide and imidazole flips of Asn, Gln and His are not
#'   tested. For quantum chemistry a hydrogen-only optimisation is still
#'   advisable.
#' * Water, ions and other ligands are not included.
#'
#' @param x An `ouroboros_structure`, or a file path or text.
#' @param ligand Residue name of the ligand (e.g. `"BTN"`). By default the
#'   largest non-polymer group that is not water or a common additive
#'   (glycerol, sulfate, ...).
#' @param chain,resno Chain and residue number of the ligand, when there are
#'   several copies (default: the first).
#' @param cutoff Distance (Angstrom) from the ligand within which residues are
#'   kept.
#' @param residues Further residues to keep, as `"chain:resno"`, e.g.
#'   `"B:120"`.
#' @param protonation `"pH7"` or `"ccd"`, see above.
#' @param histidine `"auto"`, `"HIE"`, `"HID"` or `"HIP"`; a named vector
#'   sets single residues (the others `"auto"`), e.g. `c("A:87" = "HID")`.
#' @param deprotonate Atoms to remove a hydrogen from (formal charge -1):
#'   ligand atom names (e.g. `"OH"`, the phenol O of the GFP chromophore
#'   CRO), or `"chain:resno:atom"` for residues.
#' @param cap How peptide bonds to residues that are not kept are cut: `"H"`
#'   (hydrogen on the cut N or C) or `"CH3"` (acetyl and N-methylamide caps
#'   from the neighbouring backbone), see above.
#' @param altloc Passed to [structure_atoms()].
#' @param optimise_h Turn the hydrogens of rotatable terminal groups (OH,
#'   SH, NH3+, CH3) about their bonds to make hydrogen bonds and avoid
#'   clashes (with the site and the surrounding protein).
#' @return An `ouroboros_site`, an `ouroboros_molecule` with the extra
#'   columns `atom`, `resname`, `chain`, `resno` and `part` (`"ligand"`,
#'   `"residue"`, `"cap"`), the ligand first. Attributes: `charge` (net
#'   charge), `residues` (data frame of kept residues with their minimum
#'   distance to the ligand and charge), `ligand` (`resname`, `chain`,
#'   `resno`, `charge`), `source`, `bonds`, `cap_residues` (residues that
#'   give atoms to methyl caps, `"chain:resno"`) and `fragments` (see
#'   [site_fragments()]).
#' @examples
#' \dontrun{
#' sav <- rcsb_structure("3RY2")            # streptavidin with biotin
#' site <- binding_site(sav, "BTN", cutoff = 4)
#' site
#' NGLVieweR_mole(site)
#' NGLVieweR_structure(sav) |> addBindingSite(site)
#' }
#' @export
binding_site <- function(x, ligand = NULL, chain = NULL, resno = NULL, cutoff = 4.5,
                         residues = NULL, protonation = c("pH7", "ccd"),
                         histidine = "auto", deprotonate = NULL, cap = c("H", "CH3"),
                         altloc = "first", optimise_h = TRUE) {
  protonation <- match.arg(protonation)
  cap <- match.arg(cap)
  if (!inherits(x, "ouroboros_structure")) x <- read_structure(x)
  a <- .site_atoms(x, altloc)
  lig <- .pick_ligand(a, ligand, chain, resno)
  la <- a[a$key == lig$key, , drop = FALSE]
  # residues within the cutoff
  pa <- a[a$polymer & a$key != lig$key, , drop = FALSE]
  d2 <- outer(pa$x, la$x, "-")^2 + outer(pa$y, la$y, "-")^2 + outer(pa$z, la$z, "-")^2
  dmin <- tapply(sqrt(apply(d2, 1, min)), pa$key, min)
  keep <- names(dmin)[dmin <= cutoff]
  if (length(residues)) {
    extra <- unique(pa$key[paste(pa$chain, pa$resno, sep = ":") %in% residues])
    miss <- setdiff(residues, unique(paste(pa$chain, pa$resno, sep = ":")))
    if (length(miss)) warning("binding_site: residues not found: ", paste(miss, collapse = ", "),
                              call. = FALSE)
    keep <- union(keep, extra)
  }
  first <- !duplicated(pa$key)
  rk <- pa[first, c("key", "chain", "resno", "icode", "resname")]
  rk <- rk[rk$key %in% keep, , drop = FALSE]
  rk <- rk[order(rk$chain, rk$resno, rk$icode), , drop = FALSE]
  his <- .his_states(rk, histidine, a)
  keys <- c(lig$key, rk$key)
  links <- .covalent_links(a, keys)
  opts <- list(protonation = protonation, his = his, deprotonate = deprotonate)
  trim <- list()
  if (cap == "CH3") {
    # peptide bonds to residues not kept: take their backbone atoms next to
    # the cut (acetyl- and N-methylamide-like caps)
    poly_keys <- unique(a$key[a$polymer])
    pep <- links[!links$pkey %in% keys & links$pkey %in% poly_keys &
                   links$patom %in% c("N", "C"), , drop = FALSE]
    for (r in seq_len(nrow(pep))) {
      add <- if (pep$patom[r] == "N") c("N", "CA") else c("C", "O", "CA")
      trim[[pep$pkey[r]]] <- union(trim[[pep$pkey[r]]], add)
    }
    if (length(trim)) links <- rbind(links, .covalent_links(a, names(trim)))
  }
  parts <- .site_parts(a, c(keys, names(trim)), c(keys, names(trim)), links, lig$key, opts,
                       trim)
  site <- .assemble_site(parts, rk, lig, dmin, x, cutoff)
  attr(site, "deprotonate") <- deprotonate
  attr(site, "cap_residues") <- unique(vapply(names(trim), function(k) {
    i <- match(k, a$key); paste0(a$chain[i], ":", a$resno[i])
  }, ""))
  if (optimise_h) {
    env <- a[!a$key %in% keys, , drop = FALSE]
    site <- .optimise_rotors(site, env)
  }
  # each residue and the ligand alone, capped, with the site's hydrogens
  frag <- lapply(keys, function(k) {
    # (warnings were given for the site already)
    f <- suppressWarnings(.assemble_site(
      .site_parts(a, k, k, links[links$key == k, , drop = FALSE], lig$key, opts),
      rk[rk$key == k, , drop = FALSE], lig, dmin, x, cutoff))
    id_s <- paste(site$chain, site$resno, site$atom, site$part)
    hit <- match(paste(f$chain, f$resno, f$atom, f$part), id_s)
    ok <- !is.na(hit)
    f$x[ok] <- site$x[hit[ok]]; f$y[ok] <- site$y[hit[ok]]; f$z[ok] <- site$z[hit[ok]]
    attr(f, "title") <- if (k == lig$key) paste(lig$resname, "(ligand)") else
      paste0(f$resname[1], f$resno[1], ":", f$chain[1])
    f <- .as_fragment(f)
    f
  })
  names(frag) <- c("ligand", if (nrow(rk)) paste0(rk$resname, rk$resno, ":", rk$chain))
  attr(site, "fragments") <- frag
  site
}

#' Fragments of a binding site
#'
#' `site_fragments()` returns the ligand and each residue of a
#' [binding_site()] result as separate molecules, each capped with hydrogens
#' where it was bonded to the rest of the site (the residues of a chain
#' segment are separated), with the hydrogens of the site. They are used for
#' [interaction_energies()].
#'
#' @param site A [binding_site()] result.
#' @return A named list of `ouroboros_molecule`s (`"ligand"`, then e.g.
#'   `"ASN23:A"`), each with attribute `charge`.
#' @export
site_fragments <- function(site) {
  if (!inherits(site, "ouroboros_site")) {
    stop("site_fragments: 'site' must be a binding_site() result.", call. = FALSE)
  }
  attr(site, "fragments")
}

.as_fragment <- function(f) {
  ch <- attr(f, "charge")
  b <- attr(f, "bonds")
  m <- molecule(f$symbol, f$x, f$y, f$z, label = f$label, formal_charge = f$formal_charge,
                bonds = cbind(b$from, b$to, b$order), title = attr(f, "title"))
  for (k in c("atom", "resname", "chain", "resno", "part")) m[[k]] <- f[[k]]
  attr(m, "charge") <- ch
  m
}

#' @export
print.ouroboros_site <- function(x, ...) {
  l <- attr(x, "ligand"); r <- attr(x, "residues")
  if (is.null(l) || is.null(r) || !"symbol" %in% names(x)) {   # a subset
    print(as.data.frame(unclass(x))[names(x)])
    return(invisible(x))
  }
  cat("<ouroboros_site> ", l$resname, " ", l$chain, l$resno, " in ", attr(x, "source"),
      ": ", nrow(x), " atoms, net charge ", attr(x, "charge"), ", ", nrow(r), " residues\n",
      sep = "")
  lab <- paste0(r$resname, r$resno, ":", r$chain, ifelse(r$charge != 0,
                sprintf("(%+d)", r$charge), ""))
  if (nrow(r)) cat(strwrap(paste(lab, collapse = " "), indent = 2, exdent = 2, width = 78),
                  sep = "\n")
  cat("  ", .hill_formula(x$symbol), "\n", sep = "")
  invisible(x)
}

#' Show a binding site in a protein
#'
#' Adds the residues of a [binding_site()] result to a widget from
#' [NGLVieweR_structure()]: their side chains as sticks, residue labels, and
#' NGL's contacts between ligand and residues (hydrogen bonds, ionic
#' interactions, cation-pi and pi-stacking; NGL infers them from the heavy
#' atoms), and zooms to the site.
#'
#' @param NGLVieweR An NGLVieweR widget showing the structure of the site.
#' @param site A [binding_site()] result.
#' @param representation NGL representation of the residues.
#' @param labels Label the residues.
#' @param contacts Show NGL contacts between ligand and residues.
#' @param focus Zoom to the site.
#' @param param Further NGL parameters of the residue representation.
#' @param values Colour each residue by a value instead of by element: an
#'   [interaction_energies()] result (its `e_int`), or a numeric vector named
#'   like the residues (`"ASP128:A"`). Residues without a value are grey.
#' @param palette Colours from the lower to the upper limit (default blue,
#'   attractive, to red, repulsive).
#' @param limits Values at the ends of the palette; default symmetric about
#'   zero.
#' @return The widget.
#' @export
addBindingSite <- function(NGLVieweR, site, representation = "licorice", labels = TRUE,
                           contacts = TRUE, focus = TRUE, param = list(), values = NULL,
                           palette = c("#2166AC", "white", "#B2182B"), limits = NULL) {
  if (!inherits(site, "ouroboros_site")) {
    stop("addBindingSite: 'site' must be a binding_site() result.", call. = FALSE)
  }
  sele <- .site_sele(site)
  r <- attr(site, "residues")
  if (nrow(r) == 0) {
    labels <- FALSE; contacts <- FALSE
    sele$residues <- "none"
  }
  w <- NGLVieweR
  if (is.null(values)) {
    w <- NGLVieweR::addRepresentation(w, representation, param = utils::modifyList(
      list(sele = paste0("(", sele$residues, ") and sidechainAttached"),
           colorScheme = "element"), param))
  } else {
    v <- if (is.data.frame(values)) stats::setNames(values$e_int, values$residue) else values
    lab <- paste0(r$resname, r$resno, ":", r$chain)
    val <- unname(v[lab])
    lim <- limits %||% (c(-1, 1) * max(abs(val), na.rm = TRUE))
    ramp <- grDevices::colorRamp(palette)
    for (k in seq_len(nrow(r))) {
      col <- if (is.na(val[k])) "lightgrey" else {
        f <- (min(max(val[k], lim[1]), lim[2]) - lim[1]) / diff(lim)
        grDevices::rgb(ramp(f), maxColorValue = 255)
      }
      w <- NGLVieweR::addRepresentation(w, representation, param = utils::modifyList(
        list(sele = sprintf("(%d:%s) and sidechainAttached", r$resno[k], r$chain[k]),
             color = col), param))
    }
  }
  w <- NGLVieweR::addRepresentation(w, "ball+stick", param = list(sele = sele$ligand,
                                                                  colorScheme = "element"))
  if (labels) {
    w <- NGLVieweR::addRepresentation(w, "label", param = list(
      sele = paste0("(", sele$residues, ") and .CA"), labelType = "res", color = "black",
      radiusType = "size", radiusSize = 0.8, zOffset = 1))
  }
  if (contacts) {
    w <- NGLVieweR::addRepresentation(w, "contact", param = list(
      sele = paste0("(", sele$residues, ") or (", sele$ligand, ")"),
      filterSele = I(c(sele$ligand, sele$residues)), weakHydrogenBond = FALSE,
      hydrophobic = FALSE, waterHydrogenBond = FALSE, backboneHydrogenBond = TRUE))
  }
  if (focus) {
    w <- .add_action(w, list(type = "focus", sele = paste0("(", sele$residues, ") or (",
                                                           sele$ligand, ")"), duration = 0))
  }
  w
}

# ---- internal ---------------------------------------------------------------

.additives <- c("HOH", "DOD", "WAT", "GOL", "EDO", "PEG", "PGE", "PG4", "1PE", "P6G", "SO4",
                "PO4", "ACT", "ACY", "FMT", "DMS", "MPD", "BME", "TRS", "IMD", "EPE", "MES",
                "CIT", "NO3", "IOD", "CL", "BR", "NA", "K", "MG", "CA", "ZN", "NI", "CD", "MN",
                "CO", "CU", "FE", "FE2", "HG", "SCN", "NH4", "IPA", "EOH", "MOH", "BU3",
                "PE4", "12P", "15P", "MLI", "TLA", "SIN", "GAI", "URE", "AZI", "CAC", "BTB")

.pick_ligand <- function(a, ligand, chain, resno) {
  het <- a[!a$polymer & !a$resname %in% c("HOH", "DOD", "WAT"), , drop = FALSE]
  if (!nrow(het)) stop("binding_site: the structure has no ligands.", call. = FALSE)
  g <- het[!duplicated(het$key), c("key", "resname", "chain", "resno")]
  g$n <- as.integer(table(het$key)[g$key])
  if (is.null(ligand)) {
    cand <- g[!g$resname %in% .additives, , drop = FALSE]
    if (!nrow(cand)) cand <- g
    cand <- cand[order(-cand$n), , drop = FALSE]
    ligand <- cand$resname[1]
    others <- setdiff(unique(g$resname), ligand)
    message("binding_site: ligand ", ligand, if (length(others))
      paste0(" (others: ", paste(others, collapse = ", "), "; choose with 'ligand')"))
  }
  s <- g[g$resname == toupper(ligand), , drop = FALSE]
  if (!is.null(chain)) s <- s[s$chain == chain, , drop = FALSE]
  if (!is.null(resno)) s <- s[s$resno == resno, , drop = FALSE]
  if (!nrow(s)) stop("binding_site: ligand ", ligand, " not found.", call. = FALSE)
  as.list(s[1, ])
}

.his_states <- function(rk, histidine, a = NULL) {
  out <- list()
  default <- if (is.null(names(histidine))) histidine[1] else "auto"
  for (k in which(rk$resname == "HIS")) {
    id <- paste0(rk$chain[k], ":", rk$resno[k])
    st <- if (!is.null(names(histidine)) && id %in% names(histidine)) histidine[[id]] else default
    if (identical(st, "auto")) st <- .his_auto(rk$key[k], a)
    out[[rk$key[k]]] <- match.arg(st, c("HIE", "HID", "HIP"))
  }
  out
}

# HID if ND1 (but not NE2) has an O acceptor within 3.2 A, else HIE
.his_auto <- function(key, a) {
  if (is.null(a)) return("HIE")
  r <- a[a$key == key, , drop = FALSE]
  o <- a[a$element == "O" & a$key != key, , drop = FALSE]
  near <- function(at) {
    p <- r[r$atom == at, , drop = FALSE]
    nrow(p) > 0 && any((o$x - p$x[1])^2 + (o$y - p$y[1])^2 + (o$z - p$z[1])^2 < 3.2^2)
  }
  if (near("ND1") && !near("NE2")) "HID" else "HIE"
}

.metals <- c("LI", "NA", "K", "RB", "CS", "MG", "CA", "SR", "BA", "MN", "FE", "CO", "NI",
             "CU", "ZN", "CD", "HG", "MO", "W", "PT", "PD", "AU", "AG", "AL", "GA")

# Heavy atoms with residue keys and a polymer flag (residues with N, CA, C)
.site_atoms <- function(x, altloc) {
  a <- structure_atoms(x, altloc = altloc, hydrogens = FALSE)
  a$key <- paste(a$chain, a$resno, a$icode, sep = "|")
  polymer <- tapply(a$atom, a$key, function(v) all(c("N", "CA", "C") %in% v))
  a$polymer <- unname(polymer[a$key])
  a
}

# Covalent bonds from atoms of residues 'keys' to atoms of other residues
# (peptide bonds, disulfides, ligand-protein links); not to water or metals
.covalent_links <- function(a, keys) {
  none <- data.frame(key = character(), atom = character(), pkey = character(),
                     patom = character(), px = numeric(), py = numeric(), pz = numeric())
  ok <- !a$resname %in% c("HOH", "DOD", "WAT") & !toupper(a$element) %in% .metals
  own <- a[ok & a$key %in% keys, , drop = FALSE]
  oth <- a[ok, , drop = FALSE]
  lo <- c(min(own$x), min(own$y), min(own$z)) - 2.5
  hi <- c(max(own$x), max(own$y), max(own$z)) + 2.5
  oth <- oth[oth$x > lo[1] & oth$x < hi[1] & oth$y > lo[2] & oth$y < hi[2] &
               oth$z > lo[3] & oth$z < hi[3], , drop = FALSE]
  if (!nrow(own) || !nrow(oth)) return(none)
  d <- sqrt(outer(own$x, oth$x, "-")^2 + outer(own$y, oth$y, "-")^2 +
              outer(own$z, oth$z, "-")^2)
  lim <- ifelse(outer(own$element == "S", oth$element == "S", "|"), 2.25, 1.9)
  w <- which(d < lim & outer(own$key, oth$key, "!="), arr.ind = TRUE)
  if (!nrow(w)) return(none)
  data.frame(key = own$key[w[, 1]], atom = own$atom[w[, 1]], pkey = oth$key[w[, 2]],
             patom = oth$atom[w[, 2]], px = oth$x[w[, 2]], py = oth$y[w[, 2]],
             pz = oth$z[w[, 2]], stringsAsFactors = FALSE)
}

.site_parts <- function(a, keys, kept, links, lig_key, opts, trim = list()) {
  lapply(keys, function(k) {
    ra <- a[a$key == k, , drop = FALSE]
    part <- if (k == lig_key) "ligand" else "residue"
    if (!is.null(trim[[k]])) {
      ra <- ra[ra$atom %in% trim[[k]], , drop = FALSE]
      part <- "cap"
    }
    .site_part(ra, rcsb_chem_comp(ra$resname[1]), part,
               links[links$key == k, , drop = FALSE], kept, opts)
  })
}

.xh_length <- c(C = 1.09, N = 1.01, O = 0.96, S = 1.34, P = 1.42, SE = 1.47)

# One residue or the ligand: crystal heavy atoms, placed hydrogens and caps.
# Bonds to residues in 'kept' are kept (returned in 'ext'); other bonds to
# other residues, and missing template neighbours, become hydrogen caps.
.site_part <- function(ra, tmpl, part, links, kept, opts) {
  t <- tmpl$atoms; tb <- tmpl$bonds
  res <- ra$resname[1]; key <- ra$key[1]
  heavy <- ra[ra$atom %in% t$atom, , drop = FALSE]
  heavy <- heavy[!duplicated(heavy$atom), , drop = FALSE]
  unknown <- setdiff(ra$atom, t$atom)
  if (length(unknown)) {
    warning("binding_site: atoms of ", res, " ", ra$chain[1], ra$resno[1],
            " not in the CCD entry (ignored): ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  present <- heavy$atom
  charge <- stats::setNames(t$charge, t$atom)
  elem <- stats::setNames(t$element, t$atom)
  nb <- function(n) unique(c(tb$atom_2[tb$atom_1 == n], tb$atom_1[tb$atom_2 == n]))
  hs <- t$atom[t$element %in% c("H", "D")]
  parent <- stats::setNames(vapply(hs, function(h) nb(h)[1] %||% NA_character_, ""), hs)
  leaving <- t$atom[t$leaving]
  xyz <- as.matrix(heavy[c("x", "y", "z")]); rownames(xyz) <- heavy$atom
  txyz <- as.matrix(t[c("x", "y", "z")]); rownames(txyz) <- t$atom
  pseudo <- list()      # linked atom -> pseudo reference along the link
  with_pseudo <- function(ref) unique(c(ref, unlist(pseudo[intersect(ref, names(pseudo))])))
  place <- function(h, p) {
    # the parent and its heavy neighbours fix the local frame; if they are
    # too few, the template atom that a link replaces (placed along the
    # link), then the next shell (terminal groups: sets the torsion to the
    # template's)
    real <- setdiff(rownames(xyz), unlist(pseudo))
    ref <- intersect(unique(c(p, setdiff(nb(p), hs))), real)
    if (length(ref) < 3) {
      ref <- intersect(unique(c(ref, setdiff(unlist(lapply(ref, nb)), hs))), real)
    }
    if (length(ref) < 3) ref <- with_pseudo(ref)
    if (length(ref) < 3) return(NULL)
    fit <- .kabsch(txyz[ref, , drop = FALSE], xyz[ref, , drop = FALSE])
    v <- as.vector(fit$rotation %*% txyz[h, ] + fit$translation)
    if (!p %in% rownames(xyz)) return(v)
    # keep the template's bond length to the parent
    d <- v - xyz[p, ]
    xyz[p, ] + d * sqrt(sum((txyz[h, ] - txyz[p, ])^2)) / sqrt(sum(d^2))
  }
  along <- function(from, to, len) { v <- to - from; from + len * v / sqrt(sum(v^2)) }
  hlen <- function(atom) .xh_length[[toupper(elem[[atom]])]] %||% 1.0
  drop <- character()
  caps <- list(); ext <- list(); linked <- character()
  partner <- list()
  for (r in seq_len(nrow(links))) {
    at <- links$atom[r]
    if (!at %in% present) next
    lv <- intersect(nb(at), leaving)
    lv_h <- unlist(lapply(lv, function(v) intersect(nb(v), hs)))
    replaced <- NULL
    if (length(lv)) {
      drop <- c(drop, lv, lv_h)
      replaced <- lv[1]
    } else {
      hh <- setdiff(intersect(nb(at), hs), drop)
      if (length(hh)) { drop <- c(drop, hh[length(hh)]); replaced <- hh[length(hh)] }
    }
    linked <- c(linked, at)
    pxyz <- c(links$px[r], links$py[r], links$pz[r])
    partner[[at]] <- pxyz
    if (!is.null(replaced) && is.null(pseudo[[at]])) {
      nm <- paste0("@", replaced)
      d_t <- sqrt(sum((txyz[replaced, ] - txyz[at, ])^2))
      v <- pxyz - xyz[at, ]
      xyz <- rbind(xyz, xyz[at, ] + d_t * v / sqrt(sum(v^2)))
      rownames(xyz)[nrow(xyz)] <- nm
      txyz <- rbind(txyz, txyz[replaced, ])
      rownames(txyz)[nrow(txyz)] <- nm
      pseudo[[at]] <- nm
    }
    if (links$pkey[r] %in% kept) {
      ext[[length(ext) + 1]] <- c(key, at, links$pkey[r], links$patom[r])
    } else {
      caps[[length(caps) + 1]] <- list(parent = at, xyz = along(xyz[at, ], pxyz, hlen(at)))
    }
  }
  # template heavy neighbours missing in the structure (C-terminal OXT,
  # truncated side chains): cap the bond with a hydrogen
  for (at in present) {
    miss <- setdiff(setdiff(nb(at), hs), c(present, drop))
    for (m in miss) {
      if (at %in% linked && m %in% leaving) next
      v <- place(m, at)
      if (is.null(v)) next
      caps[[length(caps) + 1]] <- list(parent = at, xyz = along(xyz[at, ], v, hlen(at)))
      drop <- c(drop, m, intersect(nb(m), hs))
      if (!m %in% leaving && part != "cap") {
        warning("binding_site: ", res, " ", ra$chain[1], ra$resno[1], " lacks atom ", m,
                "; capped with H.", call. = FALSE)
      }
    }
  }
  drop <- c(drop, hs[!parent[hs] %in% present])
  bond_order <- function(p, q) {
    i <- which((tb$atom_1 == p & tb$atom_2 == q) | (tb$atom_1 == q & tb$atom_2 == p))
    if (length(i)) tb$order[i[1]] else 0L
  }
  set_order <- function(p, q, o) {
    i <- which((tb$atom_1 == p & tb$atom_2 == q) | (tb$atom_1 == q & tb$atom_2 == p))
    tb$order[i] <<- o
  }
  if (opts$protonation == "pH7") {
    # acids: an O-H on C or S that also bears a doubly bonded O
    for (h in setdiff(hs, drop)) {
      o <- parent[[h]]
      if (elem[[o]] != "O") next
      cen <- setdiff(nb(o), h)
      if (length(cen) != 1 || !elem[[cen]] %in% c("C", "S")) next
      dbl <- vapply(setdiff(nb(cen), o), function(q) {
        elem[[q]] == "O" && bond_order(cen, q) == 2L && q %in% present
      }, TRUE)
      if (any(dbl)) { drop <- c(drop, h); charge[o] <- -1L }
    }
    if (res == "HIS") {
      st <- opts$his[[key]] %||% "HIE"
      if (st != "HIP") {
        charge[c("ND1", "NE2")] <- 0L
        if (st == "HIE") drop <- c(drop, "HD1") else {
          drop <- c(drop, "HE2")
          set_order("ND1", "CE1", 1L); set_order("CE1", "NE2", 2L)
        }
      }
    }
  }
  # explicit deprotonation: "ATOM" (ligand) or "chain:resno:ATOM"
  dp <- opts$deprotonate
  if (length(dp)) {
    mine <- if (part == "ligand") dp[!grepl(":", dp)] else character()
    tag <- paste0(ra$chain[1], ":", ra$resno[1], ":")
    mine <- c(mine, sub(tag, "", dp[startsWith(dp, tag)], fixed = TRUE))
    for (at in mine) {
      hh <- setdiff(intersect(nb(at), hs), drop)
      if (!length(hh)) {
        warning("binding_site: no hydrogen on ", res, " ", at, " to remove.", call. = FALSE)
        next
      }
      drop <- c(drop, hh[length(hh)]); charge[at] <- charge[[at]] - 1L
    }
  }
  keep_h <- setdiff(hs, drop)
  hxyz <- list(); hnames <- character()
  for (h in keep_h) {
    p <- parent[[h]]
    # an H on an sp2 N bonded to another residue (amide H): on the bisector
    v <- if (p %in% names(partner) && elem[[p]] == "N" &&
             length(setdiff(intersect(nb(p), present), linked)) == 1 &&
             length(intersect(setdiff(nb(p), hs), present)) == 1) {
      q <- intersect(setdiff(nb(p), hs), present)
      u1 <- xyz[p, ] - partner[[p]]; u2 <- xyz[p, ] - xyz[q, ]
      u <- u1 / sqrt(sum(u1^2)) + u2 / sqrt(sum(u2^2))
      xyz[p, ] + hlen(p) * u / sqrt(sum(u^2))
    } else place(h, p)
    if (is.null(v)) next
    hxyz[[length(hxyz) + 1]] <- v; hnames <- c(hnames, h)
  }
  n_h <- length(hnames); n_c <- length(caps)
  cap_names <- if (n_c) make.unique(paste0("HL", vapply(caps, `[[`, "", "parent")), sep = "_") else
    character()
  atoms <- data.frame(
    atom = c(heavy$atom, hnames, cap_names),
    element = c(heavy$element, rep("H", n_h + n_c)),
    x = c(heavy$x, vapply(hxyz, `[`, 0, 1), vapply(caps, function(c) c$xyz[1], 0)),
    y = c(heavy$y, vapply(hxyz, `[`, 0, 2), vapply(caps, function(c) c$xyz[2], 0)),
    z = c(heavy$z, vapply(hxyz, `[`, 0, 3), vapply(caps, function(c) c$xyz[3], 0)),
    part = c(rep(part, nrow(heavy) + n_h), rep("cap", n_c)),
    stringsAsFactors = FALSE)
  atoms$charge <- unname(charge[atoms$atom]) %|na|% 0L
  atoms$charge[atoms$part == "cap"] <- 0L
  bonds <- tb[tb$atom_1 %in% atoms$atom & tb$atom_2 %in% atoms$atom &
                !(tb$atom_1 %in% drop | tb$atom_2 %in% drop), c("atom_1", "atom_2", "order")]
  if (n_c) bonds <- rbind(bonds, data.frame(atom_1 = vapply(caps, `[[`, "", "parent"),
                                            atom_2 = cap_names, order = 1L))
  atoms$resname <- res; atoms$chain <- ra$chain[1]; atoms$resno <- ra$resno[1]
  atoms$key <- key
  ext <- if (length(ext)) as.data.frame(do.call(rbind, ext), stringsAsFactors = FALSE) else
    data.frame(V1 = character(), V2 = character(), V3 = character(), V4 = character())
  names(ext) <- c("key", "atom", "pkey", "patom")
  list(atoms = atoms, bonds = bonds, ext = ext)
}

.assemble_site <- function(parts, rk, lig, dmin, x, cutoff) {
  atoms <- do.call(rbind, lapply(parts, `[[`, "atoms"))
  id <- paste(atoms$key, atoms$atom)
  b <- do.call(rbind, lapply(parts, function(p) {
    if (!nrow(p$bonds)) return(NULL)
    k <- p$atoms$key[1]
    data.frame(i = match(paste(k, p$bonds$atom_1), id), j = match(paste(k, p$bonds$atom_2), id),
               order = p$bonds$order)
  }))
  ext <- do.call(rbind, lapply(parts, `[[`, "ext"))
  if (!is.null(ext) && nrow(ext)) {
    e <- data.frame(i = match(paste(ext$key, ext$atom), id),
                    j = match(paste(ext$pkey, ext$patom), id), order = 1L)
    e <- e[stats::complete.cases(e), , drop = FALSE]
    e <- e[!duplicated(paste(pmin(e$i, e$j), pmax(e$i, e$j))), , drop = FALSE]
    b <- rbind(b, e)
  }
  b <- b[stats::complete.cases(b), , drop = FALSE]
  m <- molecule(atoms$element, atoms$x, atoms$y, atoms$z,
                label = ifelse(atoms$part == "ligand", atoms$atom,
                               paste0(atoms$resname, atoms$resno, ":", atoms$atom)),
                formal_charge = atoms$charge, bonds = as.matrix(b),
                title = sprintf("%s %s%d site in %s %s (%g A)", lig$resname, lig$chain,
                                lig$resno, x$source, x$id, cutoff))
  m$atom <- atoms$atom; m$resname <- atoms$resname; m$chain <- atoms$chain
  m$resno <- atoms$resno; m$part <- atoms$part
  rch <- tapply(atoms$charge, atoms$key, sum)
  residues <- data.frame(chain = rk$chain, resno = rk$resno, icode = rk$icode,
                         resname = rk$resname, distance = unname(round(dmin[rk$key], 2)),
                         charge = as.integer(unname(rch[rk$key])), stringsAsFactors = FALSE)
  attr(m, "charge") <- sum(atoms$charge)
  attr(m, "residues") <- residues
  attr(m, "ligand") <- list(resname = lig$resname, chain = lig$chain, resno = lig$resno,
                            charge = sum(atoms$charge[atoms$part == "ligand"]))
  attr(m, "source") <- paste(x$source, x$id)
  class(m) <- c("ouroboros_site", class(m))
  m
}

.site_sele <- function(site) {
  r <- attr(site, "residues"); l <- attr(site, "ligand")
  ic <- ifelse(nzchar(r$icode), paste0("^", r$icode), "")
  list(residues = paste(paste0(r$resno, ic, ":", r$chain), collapse = " or "),
       ligand = sprintf("[%s] and %d:%s", l$resname, l$resno, l$chain))
}

# Greedy torsion scan of terminal hydrogen groups; env = heavy atoms of the
# surrounding protein (not in the site)
.optimise_rotors <- function(m, env, step = 10, sweeps = 3) {
  b <- attr(m, "bonds")
  n <- nrow(m)
  nbr <- split(c(b$to, b$from), factor(c(b$from, b$to), levels = seq_len(n)))
  heavy <- m$symbol != "H"
  groups <- list()
  for (p in which(heavy & m$symbol %in% c("O", "N", "C", "S"))) {
    nb <- nbr[[p]]
    hs <- nb[!heavy[nb]]; hv <- nb[heavy[nb]]
    if (length(hv) != 1 || !length(hs)) next
    if (m$symbol[p] == "N" && length(hs) < 3) next     # amides, ring NH: not rotors
    if (m$symbol[p] == "C" && length(hs) < 3) next     # only methyls
    groups[[length(groups) + 1]] <- list(p = p, q = hv, h = hs, polar = m$symbol[p] != "C")
  }
  if (!length(groups)) return(m)
  xyz <- as.matrix(m[c("x", "y", "z")])
  exyz <- as.matrix(env[c("x", "y", "z")])
  # acceptors: O, and N with fewer than three bonds (e.g. His ND1 in HIE)
  nb_count <- lengths(nbr)
  acc <- m$symbol == "O" | (m$symbol == "N" & nb_count < 3)
  e_acc <- env$element == "O"
  rot <- function(v, k, th) {     # Rodrigues rotation of v about unit axis k
    v * cos(th) + cross(k, v) * sin(th) + k * sum(k * v) * (1 - cos(th))
  }
  cross <- function(a, b) c(a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3],
                            a[1] * b[2] - a[2] * b[1])
  score_h <- function(hp, hi, g) {
    excl <- unique(c(g$p, g$q, g$h, nbr[[g$q]]))
    d <- sqrt(colSums((t(xyz) - hp)^2)); d[excl] <- Inf
    de <- if (nrow(exyz)) sqrt(colSums((t(exyz) - hp)^2)) else numeric()
    sc <- 0
    hh <- d[!heavy]; sc <- sc + sum(pmax(1.9 - hh, 0)^2) * 10
    dh <- d[heavy]; ah <- acc[heavy]
    if (g$polar) {
      hb <- c(dh[ah], de[e_acc])
      sc <- sc - sum(hb >= 1.5 & hb <= 2.6 & is.finite(hb)) -
        sum(pmax(0, 1 - abs(hb - 1.9) / 0.7)[is.finite(hb)])
      sc <- sc + sum(pmax(2.3 - c(dh[!ah], de[!e_acc]), 0)^2) * 10 +
        sum(pmax(1.5 - hb, 0)^2) * 10
    } else {
      sc <- sc + sum(pmax(2.3 - c(dh, de), 0)^2) * 10
    }
    sc
  }
  for (sw in seq_len(sweeps)) {
    changed <- FALSE
    for (g in groups) {
      k <- xyz[g$p, ] - xyz[g$q, ]; k <- k / sqrt(sum(k^2))
      base <- lapply(g$h, function(h) xyz[h, ] - xyz[g$p, ])
      ths <- seq(0, 360 - step, by = step) * pi / 180
      sc <- vapply(ths, function(th) {
        sum(vapply(seq_along(g$h), function(i) {
          score_h(xyz[g$p, ] + rot(base[[i]], k, th), g$h[i], g)
        }, 0))
      }, 0)
      best <- which.min(sc)
      if (best != 1 && sc[best] < sc[1] - 1e-9) {
        for (i in seq_along(g$h)) xyz[g$h[i], ] <- xyz[g$p, ] + rot(base[[i]], k, ths[best])
        changed <- TRUE
      }
    }
    if (!changed) break
  }
  m$x <- xyz[, 1]; m$y <- xyz[, 2]; m$z <- xyz[, 3]
  m
}
