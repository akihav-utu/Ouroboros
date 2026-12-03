#' Point charges of a protein
#'
#' `protein_charges()` gives the atoms of a protein the partial charges of
#' the Amber ff14SB force field, as point charges for QM/MM embedding of a
#' quantum chemistry region (PySCF `qmmm.mm_charge`, in 'RPySCF'
#' [RPySCF::qmmm_mm_charge()]) or for the electrostatic potential of the
#' protein ([addMep()] with `point_charges`). The charges are read from the
#' force field file of 'OpenMM' (Python package `openmm`, which must be
#' installed; Ouroboros does not include the force field).
#'
#' Far from the QM region the charges are united-atom: each heavy atom
#' carries the charges of its hydrogens, so the hydrogens of an X-ray
#' structure are not needed. Near it (`explicit_h`) hydrogens are added and
#' all atoms carry their own charges. Residue variants follow the same rules as [binding_site()]: Asp,
#' Glu, Lys and Arg charged, His as `histidine`, Cys in
#' disulfides as CYX; the first residue of a chain and residues with an OXT
#' atom get the N- and C-terminal charges. Selenomethionine (MSE) is treated
#' as methionine. Other residues (ligands, modified residues, the GFP
#' chromophore), water and ions get no charges and are reported. Residues
#' with truncated side chains (common for disordered surface residues) keep
#' their integer charge: the charge of the missing atoms is put on the
#' outermost side-chain atom present.
#'
#' @param x An `ouroboros_structure`, or a file path or text.
#' @param exclude Residues without charges, normally the QM region: a
#'   [binding_site()] result (its ligand, residues and the residues of
#'   methyl caps), or `"chain:resno"` strings.
#' @param neighbours Also exclude residues covalently bonded to the excluded
#'   ones (a point charge next to a hydrogen link atom would polarise the QM
#'   region unphysically). Each excluded residue removes its whole, nearly
#'   neutral, charge set.
#' @param histidine As in [binding_site()]: `"auto"` (HID when ND1, but not
#'   NE2, has an oxygen acceptor within 3.2 Angstrom), `"HIE"`, `"HID"` or
#'   `"HIP"`; a named vector sets single residues, e.g. `c("A:148" = "HID")`.
#' @param explicit_h Residues with a heavy atom within this distance
#'   (Angstrom) of the excluded [binding_site()] get hydrogens (placed as in
#'   [binding_site()], with the rotor optimisation, so polar hydrogens point
#'   to the QM region where they can) and all-atom charges. Hydrogen bonds to
#'   the QM region then act through the O-H and N-H dipoles, which the
#'   united-atom charges lose. `0` for united-atom charges only.
#' @param altloc Passed to [structure_atoms()].
#' @return A data frame `chain`, `resno`, `resname` (the ff14SB residue
#'   name, e.g. `"HIE"`, `"NMET"`), `atom`, `x`, `y`, `z` (Angstrom) and
#'   `charge` (e), with attributes `total` (sum), `excluded` (residues left
#'   out), `uncharged` (other residues without charges) and `truncated`
#'   (residues with missing side-chain atoms).
#' @references J. A. Maier, C. Martinez, K. Kasavajhala, L. Wickstrom, K. E.
#'   Hauser and C. Simmerling, ff14SB: improving the accuracy of protein side
#'   chain and backbone parameters from ff99SB, J. Chem. Theory Comput. 11,
#'   3696 (2015). \doi{10.1021/acs.jctc.5b00255}
#'
#'   P. Eastman et al., OpenMM 8: molecular dynamics simulation with machine
#'   learning potentials, J. Phys. Chem. B 128, 109 (2024).
#'   \doi{10.1021/acs.jpcb.3c06662}
#' @examples
#' \dontrun{
#' gfp <- rcsb_structure("1EMA")
#' qm <- binding_site(gfp, "CRO", cutoff = 0, deprotonate = "OH")  # chromophore
#' mm <- protein_charges(gfp, exclude = qm)
#' mol <- RPySCF::gto_M(atom = as_atom(qm), charge = attr(qm, "charge"), basis = "6-31g*")
#' mf <- RPySCF::qmmm_mm_charge(RPySCF::dft_RKS(mol), as.matrix(mm[c("x", "y", "z")]),
#'                              mm$charge, unit = "Angstrom")
#' }
#' @export
protein_charges <- function(x, exclude = NULL, neighbours = TRUE, histidine = "auto",
                            explicit_h = if (inherits(exclude, "ouroboros_site")) 6 else 0,
                            altloc = "first") {
  if (!inherits(x, "ouroboros_structure")) x <- read_structure(x)
  ff <- .ff14sb()
  a <- .site_atoms(x, altloc)
  a$element[a$resname == "MSE" & a$atom == "SE"] <- "S"
  a$atom[a$resname == "MSE" & a$atom == "SE"] <- "SD"
  a$resname[a$resname == "MSE"] <- "MET"
  ex <- if (inherits(exclude, "ouroboros_site")) {
    l <- attr(exclude, "ligand"); r <- attr(exclude, "residues")
    c(paste0(l$chain, ":", l$resno), if (nrow(r)) paste0(r$chain, ":", r$resno),
      attr(exclude, "cap_residues"))
  } else as.character(exclude)
  a$cr <- paste0(a$chain, ":", a$resno)
  ex_keys <- unique(a$key[a$cr %in% ex])
  if (neighbours && length(ex_keys)) {
    ln <- .covalent_links(a, ex_keys)
    ex_keys <- union(ex_keys, ln$pkey)
  }
  pol <- a[a$polymer & !a$key %in% ex_keys, , drop = FALSE]
  # residue variants
  res <- pol[!duplicated(pol$key), c("key", "chain", "resno", "resname")]
  links <- .covalent_links(a, res$key)
  his <- .his_states(res, histidine, a)
  first_in_chain <- !duplicated(a$chain[a$polymer])
  first_keys <- a$key[a$polymer][first_in_chain]
  oxt <- unique(pol$key[pol$atom == "OXT"])
  ss <- unique(links$key[links$atom == "SG" & links$patom == "SG"])
  variant <- function(k, rn) {
    v <- switch(rn, HIS = his[[k]] %||% "HIE", CYS = if (k %in% ss) "CYX" else "CYS", rn)
    if (k %in% first_keys && !is.null(ff[[paste0("N", v)]])) v <- paste0("N", v)
    else if (k %in% oxt && !is.null(ff[[paste0("C", v)]])) v <- paste0("C", v)
    v
  }
  res$template <- mapply(variant, res$key, res$resname, USE.NAMES = FALSE)
  known <- !vapply(ff[res$template], is.null, TRUE)
  pol$template <- res$template[match(pol$key, res$key)]
  pol <- pol[pol$key %in% res$key[known], , drop = FALSE]
  q <- vapply(seq_len(nrow(pol)), function(i) {
    v <- ff[[pol$template[i]]][pol$atom[i]]
    if (length(v) == 1) unname(v) else NA_real_
  }, 0)
  incomplete <- unique(pol$cr[is.na(q)])
  pol <- pol[!is.na(q), , drop = FALSE]
  q <- q[!is.na(q)]
  # truncated side chains: the charge of the missing atoms goes to the
  # outermost side-chain atom present, so that every residue keeps its
  # integer charge
  truncated <- character()
  for (k in unique(pol$key)) {
    i <- which(pol$key == k)
    tq <- ff[[pol$template[i[1]]]]
    miss <- setdiff(names(tq), pol$atom[i])
    if (!length(miss)) next
    side <- i[!pol$atom[i] %in% c("N", "CA", "C", "O", "OXT")]
    tgt <- if (length(side)) side[which.max(match(pol$atom[side], names(tq)))] else
      i[pol$atom[i] == "CA"][1]
    if (is.na(tgt)) tgt <- i[1]
    q[tgt] <- q[tgt] + sum(tq[miss])
    truncated <- c(truncated, paste0(pol$resname[i[1]], pol$resno[i[1]], ":", pol$chain[i[1]]))
  }
  if (length(truncated)) {
    message("protein_charges: ", length(truncated), " residues lack side-chain atoms (",
            paste(utils::head(truncated, 6), collapse = ", "),
            if (length(truncated) > 6) ", ...", "); their missing charge is placed on ",
            "the outermost atom present.")
  }
  others <- a[!a$polymer & !a$key %in% ex_keys & !a$resname %in% c("HOH", "DOD", "WAT"), ]
  unchar <- c(if (nrow(others)) unique(paste0(others$resname, " ", others$cr)),
              if (any(!known)) paste0(res$resname[!known], " ", res$chain[!known], ":",
                                      res$resno[!known]))
  if (length(unchar)) {
    message("protein_charges: no charges for ", paste(utils::head(unchar, 8), collapse = ", "),
            if (length(unchar) > 8) paste0(" and ", length(unchar) - 8, " more"))
  }
  if (length(incomplete)) {
    warning("protein_charges: atoms not in the ff14SB residue (e.g. missing or extra atoms) in ",
            paste(utils::head(incomplete, 8), collapse = ", "), call. = FALSE)
  }
  out <- data.frame(chain = pol$chain, resno = pol$resno, resname = pol$template,
                    atom = pol$atom, x = pol$x, y = pol$y, z = pol$z, charge = q,
                    stringsAsFactors = FALSE)
  if (explicit_h > 0 && inherits(exclude, "ouroboros_site")) {
    out <- .explicit_h_charges(out, x, exclude, explicit_h, histidine, altloc, pol)
  }
  attr(out, "total") <- sum(out$charge)
  attr(out, "excluded") <- unique(a$cr[a$key %in% ex_keys])
  attr(out, "uncharged") <- unchar
  attr(out, "truncated") <- truncated
  out
}

#' Show point charges
#'
#' Adds point charges (e.g. [protein_charges()]) to a widget as small
#' spheres, coloured red (negative) to blue (positive).
#'
#' @param NGLVieweR An NGLVieweR widget.
#' @param charges A data frame with `x`, `y`, `z` (Angstrom) and `charge`.
#' @param min_charge Show only charges with at least this magnitude.
#' @param radius Sphere radius (Angstrom).
#' @param domain Charge range of the colour scale.
#' @param name Name of the NGL component.
#' @return The widget.
#' @export
addPointCharges <- function(NGLVieweR, charges, min_charge = 0.3, radius = 0.3,
                            domain = c(-0.8, 0.8), name = "point charges") {
  ch <- charges[abs(charges$charge) >= min_charge, , drop = FALSE]
  if (!nrow(ch)) stop("addPointCharges: no charges of magnitude >= ", min_charge, ".",
                      call. = FALSE)
  a <- data.frame(record = "HETATM", atom = "Q", altloc = "", resname = "CHG", chain = "Z",
                  resno = seq_len(nrow(ch)) %% 10000L, icode = "", x = ch$x, y = ch$y,
                  z = ch$z, occupancy = 1, b = ch$charge, element = "X",
                  stringsAsFactors = FALSE)
  .add_action(NGLVieweR, list(
    type = "structure", name = name, ext = "pdb", data = .pdb_text(a),
    representations = list(list(type = "spacefill", param = list(
      radiusType = "size", radiusSize = radius, colorScheme = "bfactor",
      colorScale = I(c("red", "white", "blue")), colorDomain = I(as.numeric(domain)))))))
}

# ---- internal ---------------------------------------------------------------

# Electrostatic potential (Hartree / e) of point charges on the grid of a cube
.point_potential <- function(cube, charges) {
  n <- cube$n
  g <- expand.grid(i = seq_len(n[1]) - 1, j = seq_len(n[2]) - 1, k = seq_len(n[3]) - 1)
  pts <- sweep(as.matrix(g) %*% cube$axes, 2, cube$origin, "+")      # Bohr
  q <- as.matrix(charges[c("x", "y", "z")]) / .BOHR
  v <- numeric(nrow(pts))
  for (m in seq_len(nrow(q))) {
    r <- sqrt((pts[, 1] - q[m, 1])^2 + (pts[, 2] - q[m, 2])^2 + (pts[, 3] - q[m, 3])^2)
    v <- v + charges$charge[m] / pmax(r, 0.5)
  }
  out <- cube
  out$data <- array(v, dim = n)   # expand.grid varies i fastest, as data[i, j, k]
  out$comment <- c("Potential of point charges", "Hartree / e")
  out
}

.ff_cache <- new.env(parent = emptyenv())

# ff14SB united-atom charges from OpenMM's force field file:
# list(template = c(atom = charge)), hydrogens folded into their heavy atoms
.ff14sb <- function() {
  if (!is.null(.ff_cache$ff14sb)) return(.ff_cache$ff14sb)
  .need_python_module("openmm", "protein_charges()", "openmm")
  py <- reticulate::py_run_string("
import os, xml.etree.ElementTree as ET
import openmm.app as _app
ouroboros_ff = os.path.join(os.path.dirname(_app.__file__), 'data', 'amber14', 'protein.ff14SB.xml')
ouroboros_ua = {}
ouroboros_aa = {}
for r in ET.parse(ouroboros_ff).getroot().iter('Residue'):
    q = {a.get('name'): float(a.get('charge')) for a in r.iter('Atom')}
    heavy = {n: v for n, v in q.items() if not n.startswith('H')}
    for b in r.iter('Bond'):
        n1, n2 = b.get('atomName1'), b.get('atomName2')
        if n1.startswith('H') and n2 in heavy: heavy[n2] += q[n1]
        elif n2.startswith('H') and n1 in heavy: heavy[n1] += q[n2]
    ouroboros_ua[r.get('name')] = heavy
    ouroboros_aa[r.get('name')] = q
", convert = TRUE)
  ff <- lapply(py$ouroboros_ua, unlist)
  .ff_cache$ff14sb <- ff
  .ff_cache$ff14sb_aa <- lapply(py$ouroboros_aa, unlist)
  ff
}

.need_python_module <- function(module, what, pip) {
  if (!requireNamespace("reticulate", quietly = TRUE)) {
    stop(what, " needs the 'reticulate' package.", call. = FALSE)
  }
  if (isTRUE(tryCatch(reticulate::py_module_available(module), error = function(e) FALSE))) {
    return(invisible(TRUE))
  }
  py <- tryCatch(reticulate::py_config()$python, error = function(e) "unknown")
  stop(what, " needs the Python package '", pip, "', which is missing from the Python ",
       "used by reticulate (", py, "). With reticulate's managed environment run ",
       "reticulate::py_require(\"", pip, "\"); with your own Python run ",
       "'pip install ", pip, "' there and restart R.", call. = FALSE)
}

# Replace the united-atom charges of residues near a site by all-atom charges
# on hydrogens placed with binding_site()
.explicit_h_charges <- function(out, x, site, radius, histidine, altloc, pol) {
  aa <- .ff_cache$ff14sb_aa
  sx <- as.matrix(site[site$symbol != "H", c("x", "y", "z")])
  ox <- as.matrix(out[c("x", "y", "z")])
  near <- rep(FALSE, nrow(out))
  for (k in seq_len(nrow(sx))) {
    near <- near | ((ox[, 1] - sx[k, 1])^2 + (ox[, 2] - sx[k, 2])^2 + (ox[, 3] - sx[k, 3])^2 <
                      radius^2)
  }
  res <- unique(paste0(out$chain[near], ":", out$resno[near]))
  if (!length(res)) return(out)
  l <- attr(site, "ligand")
  env <- suppressMessages(suppressWarnings(binding_site(
    x, ligand = l$resname, chain = l$chain, resno = l$resno, cutoff = -1, residues = res,
    histidine = histidine, deprotonate = attr(site, "deprotonate"), altloc = altloc)))
  env <- env[env$part == "residue", , drop = FALSE]
  key_o <- paste0(out$chain, ":", out$resno)
  rows <- list()
  done <- character()
  for (r in res) {
    e <- env[paste0(env$chain, ":", env$resno) == r, , drop = FALSE]
    o <- out[key_o == r, , drop = FALSE]
    if (!nrow(e) || !nrow(o)) next
    tq <- aa[[o$resname[1]]]
    if (is.null(tq)) next
    qe <- unname(tq[e$atom])
    if (anyNA(qe)) {
      # names not in the ff14SB residue (should not happen for standard
      # residues): keep the united-atom charges of this residue
      next
    }
    # charges of template atoms that are missing (truncated side chains)
    miss <- sum(tq[setdiff(names(tq), e$atom)])
    if (abs(miss) > 1e-9) {
      side <- which(e$symbol != "H" & !e$atom %in% c("N", "CA", "C", "O", "OXT"))
      tgt <- if (length(side)) side[which.max(match(e$atom[side], names(tq)))] else 1L
      qe[tgt] <- qe[tgt] + miss
    }
    rows[[r]] <- data.frame(chain = e$chain, resno = e$resno, resname = o$resname[1],
                            atom = e$atom, x = e$x, y = e$y, z = e$z, charge = qe,
                            stringsAsFactors = FALSE)
    done <- c(done, r)
  }
  if (!length(done)) return(out)
  res_out <- rbind(out[!key_o %in% done, , drop = FALSE], do.call(rbind, rows))
  res_out <- res_out[order(res_out$chain, res_out$resno), , drop = FALSE]
  rownames(res_out) <- NULL
  attr(res_out, "explicit_h") <- done
  res_out
}
