# Bond orders from coordinates (RDKit); uses the RDKit helpers .rdkit_mol(),
# .rdkit_quiet() and .need_rdkit() of R/smiles.R.

#' Bond orders from coordinates
#'
#' `guess_bond_orders()` assigns bonds, bond orders (Kekule form) and formal
#' charges from the 3-D coordinates alone, with RDKit's `DetermineBonds()`
#' (connectivity from distances, then bond orders as in xyz2mol). It works
#' fragment by fragment ([molecule_fragments()]) or by the groups in `by`,
#' e.g. the `molecule` column of a crystal from [read_cif()]. Use it for XYZ
#' files, PySCF molecules and crystal structures, which have no bond orders,
#' so that viewers show double and triple bonds. Fragments RDKit cannot
#' assign (unusual valences, metals, cut networks) keep single bonds from
#' [guess_bonds()].
#'
#' Needs the Python package `rdkit` (see [smiles_molecule()]).
#'
#' @param x A molecule or anything [as_molecule()] accepts.
#' @param charge Charge of each fragment (recycled); defaults to the sum of
#'   the formal charges in each fragment.
#' @param by `NULL` (fragments from bonds guessed by distance) or a vector
#'   with one group label per atom.
#' @param quiet Do not report fragments that kept single bonds.
#' @return The molecule with a bond table (`order` 1, 2 or 3) and the formal
#'   charges RDKit assigned; `attr(x, "properties")$bond_orders` is `TRUE`
#'   for the fragments that were assigned.
#' @seealso [guess_bonds()], [molecule_inchi()], [read_cif()].
#' @examples
#' \dontrun{
#' m <- read_xyz(write_xyz(smiles_molecule("C=CC#N")))   # no bonds
#' attr(guess_bond_orders(m), "bonds")
#' }
#' @export
guess_bond_orders <- function(x, charge = NULL, by = NULL, quiet = FALSE) {
  .need_rdkit("guess_bond_orders()")
  Chem <- reticulate::import("rdkit.Chem", convert = TRUE)
  m <- as_molecule(x)
  n <- nrow(m)
  groups <- if (is.null(by)) molecule_fragments(m) else unname(split(seq_len(n), by))
  if (!is.null(charge)) charge <- rep_len(as.integer(charge), length(groups))
  bonds <- list()
  fc <- m$formal_charge
  ok <- logical(length(groups))
  for (g in seq_along(groups)) {
    i <- groups[[g]]
    sub <- m[i, ]
    attr(sub, "bonds") <- NULL
    ch <- if (is.null(charge)) sum(sub$formal_charge) else charge[g]
    rd <- if (length(i) > 1) tryCatch({
      r <- .rdkit_quiet(.rdkit_mol(sub, ch, "guess_bond_orders"))
      Chem$Kekulize(r, clearAromaticFlags = TRUE)
      r
    }, error = function(e) NULL) else NULL
    if (is.null(rd)) {
      b <- attr(guess_bonds(sub), "bonds")
      if (!is.null(b) && nrow(b)) bonds[[g]] <- data.frame(from = i[b$from], to = i[b$to],
                                                           order = rep(1L, nrow(b)))
      next
    }
    ok[g] <- TRUE
    nb <- rd$GetNumBonds()
    if (nb) {
      bb <- lapply(seq_len(nb) - 1L, function(k) {
        b <- rd$GetBondWithIdx(k)
        c(b$GetBeginAtomIdx() + 1L, b$GetEndAtomIdx() + 1L, as.integer(b$GetBondTypeAsDouble()))
      })
      bb <- do.call(rbind, bb)
      bonds[[g]] <- data.frame(from = i[bb[, 1]], to = i[bb[, 2]], order = as.integer(bb[, 3]))
    }
    fc[i] <- vapply(seq_along(i) - 1L, function(k) rd$GetAtomWithIdx(k)$GetFormalCharge(), 0L)
  }
  if (!quiet && any(!ok & lengths(groups) > 1)) {
    message("guess_bond_orders: ", sum(!ok & lengths(groups) > 1), " of ", length(groups),
            " fragments kept single bonds (RDKit could not assign bond orders).")
  }
  b <- do.call(rbind, bonds)
  if (is.null(b)) b <- data.frame(from = integer(), to = integer(), order = integer())
  m$formal_charge <- as.integer(fc)
  attr(m, "bonds") <- .as_bonds(b[order(b$from, b$to), , drop = FALSE], n)
  pr <- attr(m, "properties") %||% list()
  pr$bond_orders <- ok
  attr(m, "properties") <- pr
  m
}
