#' PubChem compounds
#'
#' A small client for PubChem's PUG REST interface
#' (<https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest>). The names follow the
#' PUG REST request grammar `compound/{namespace}/{identifier}/{operation}`:
#'
#' * `pubchem_cids()`: the operation `cids` (compound identifiers, CIDs).
#' * `pubchem_sdf()`: the output `SDF`, with `record_type` `"3d"` (a
#'   computed conformer, PubChem3D) or `"2d"`.
#' * `pubchem_property()`: the operation `property`, e.g. `MolecularFormula`,
#'   `MolecularWeight`, `SMILES`, `ConnectivitySMILES`, `InChI`, `InChIKey`,
#'   `IUPACName`, `Charge`, `XLogP`.
#' * `pubchem_molecule()`: the 3-D SDF as an `ouroboros_molecule`.
#'
#' Tautomers: PubChem standardises structures, and a compound may be stored
#' as a different tautomer than the usual one. For example, isoindigo (CID
#' 164610) is stored as 3-(2-hydroxy-1H-indol-3-yl)indol-2-one rather than
#' the dione, and its 3-D conformer follows the stored form. Even a SMILES of
#' the wanted tautomer resolves to the same record. Check the structure, e.g.
#' with `pubchem_property(cid, "SMILES")`, before computing; when it is not
#' the wanted form, build the molecule from a SMILES with
#' [smiles_molecule()] instead.
#'
#' Identifiers given by `name`, `smiles` or `inchi` are sent in a POST body,
#' so special characters need no escaping. Requests are limited to five per
#' second, as PubChem asks, and retried (up to four tries) when PubChem
#' reports overload or a gateway error (HTTP 429, 500, 502, 503, 504). Errors from PubChem are R errors of class
#' `pubchem_error` with the PUG REST fault `code` (e.g. `PUGREST.NotFound`).
#'
#' @param identifier The compound: a CID (or several, for
#'   `namespace = "cid"`), a name, SMILES, InChI or InChIKey.
#' @param namespace `"cid"`, `"name"`, `"smiles"`, `"inchi"` or `"inchikey"`.
#' @param record_type `"3d"` or `"2d"` coordinates.
#' @param file `NULL` to return the SDF text, or a file path to write it to.
#' @param properties PubChem property names.
#' @return `pubchem_cids()`: an integer vector (empty when nothing matches).
#'   `pubchem_sdf()`: SDF text (invisibly when `file` is given).
#'   `pubchem_property()`: a data frame with a `CID` column and one column
#'   per property. `pubchem_molecule()`: an `ouroboros_molecule` whose
#'   `properties` attribute holds the SDF data fields.
#' @seealso [pubchem_mole()] to build a PySCF `Mole`, [smiles_molecule()],
#'   [NGLVieweR_mole()].
#' @examples
#' \dontrun{
#' pubchem_cids("caffeine")                       # 2519
#' pubchem_property(2519, c("MolecularFormula", "IUPACName"))
#' caffeine <- pubchem_molecule("caffeine")
#' NGLVieweR_mole(caffeine)
#' write_sdf(caffeine, "caffeine.sdf")
#' }
#' @export
pubchem_cids <- function(identifier, namespace = "name") {
  txt <- tryCatch(.pug_compound(identifier, namespace, "cids/TXT"),
                  pubchem_error = function(e) {
                    if (identical(e$code, "PUGREST.NotFound")) "" else stop(e)
                  })
  cids <- suppressWarnings(as.integer(strsplit(trimws(txt), "\\s+")[[1]]))
  unique(cids[!is.na(cids) & cids > 0])
}

#' @rdname pubchem_cids
#' @export
pubchem_sdf <- function(identifier, namespace = "cid",
                        record_type = c("3d", "2d"), file = NULL) {
  record_type <- match.arg(record_type)
  txt <- .pug_compound(identifier, namespace, "SDF",
                       query = list(record_type = record_type))
  if (is.null(file)) return(txt)
  writeLines(sub("\n$", "", txt), file)
  invisible(txt)
}

#' @rdname pubchem_cids
#' @export
pubchem_property <- function(identifier,
                             properties = c("MolecularFormula", "MolecularWeight",
                                            "SMILES", "IUPACName"),
                             namespace = "cid") {
  txt <- .pug_compound(identifier, namespace,
                       paste0("property/", paste(properties, collapse = ","), "/CSV"))
  utils::read.csv(text = txt, stringsAsFactors = FALSE, check.names = FALSE)
}

#' @rdname pubchem_cids
#' @export
pubchem_molecule <- function(identifier, namespace = "name",
                             record_type = c("3d", "2d")) {
  record_type <- match.arg(record_type)
  m <- read_sdf(pubchem_sdf(identifier, namespace, record_type))
  cid <- attr(m, "properties")[["PUBCHEM_COMPOUND_CID"]]
  if (!is.null(cid)) attr(m, "title") <- paste0("PubChem CID ", cid)
  m
}

#' A PySCF molecule from PubChem
#'
#' Downloads the 3-D structure of a compound from PubChem
#' ([pubchem_molecule()]) and builds a PySCF `Mole` with 'RPySCF''s
#' `gto_M()`. The total charge is taken from the formal charges in the SDF
#' unless `charge` is given. `spin` (the number of unpaired electrons, PySCF's
#' `2S`) keeps PySCF's default of 0, so radicals need `spin = 1`.
#'
#' @inheritParams pubchem_cids
#' @param basis Basis set, passed to `gto_M()`.
#' @param charge Total charge; `NULL` for the sum of the formal charges.
#' @param ... Further arguments of `gto_M()` (e.g. `spin`, `verbose`).
#' @return A PySCF `Mole`.
#' @examples
#' \dontrun{
#' mol <- pubchem_mole("water", basis = "cc-pvdz", verbose = 0)
#' mf <- RPySCF::scf_RHF(mol)
#' mf$kernel()
#' }
#' @export
pubchem_mole <- function(identifier, namespace = "name", basis = "sto-3g",
                         charge = NULL, record_type = c("3d", "2d"), ...) {
  record_type <- match.arg(record_type)
  .need_rpyscf()
  m <- pubchem_molecule(identifier, namespace, record_type)
  if (is.null(charge)) charge <- sum(m$formal_charge)
  RPySCF::gto_M(atom = as_atom(m), basis = basis, charge = charge, ...)
}

#' More PubChem requests
#'
#' * `pubchem_synonyms()`: names of a compound (operation `synonyms`).
#' * `pubchem_conformers()`: identifiers of the computed 3-D conformers of a
#'   compound (operation `conformers`); `pubchem_conformer_sdf()` downloads
#'   one of them (`conformers/{id}/SDF`).
#' * `pubchem_search()`: synchronous structure searches by SMILES (or
#'   another namespace): `fastsimilarity_2d` (Tanimoto `threshold` in
#'   percent), `fastsubstructure`, `fastsuperstructure` and `fastidentity`,
#'   with PUG REST's names.
#'
#' @inheritParams pubchem_cids
#' @param conformer A conformer identifier from `pubchem_conformers()`.
#' @param type The PUG REST search type.
#' @param threshold Similarity threshold in percent (similarity search).
#' @param max_records Maximum number of CIDs returned.
#' @return `pubchem_synonyms()`, `pubchem_conformers()`: character vectors.
#'   `pubchem_conformer_sdf()`: SDF text. `pubchem_search()`: integer CIDs.
#' @examples
#' \dontrun{
#' head(pubchem_synonyms(2519))
#' ids <- pubchem_conformers(2519)
#' read_sdf(pubchem_conformer_sdf(ids[1]))
#' pubchem_search("CN1C=NC2=C1C(=O)N(C(=O)N2C)C", threshold = 95)
#' }
#' @export
pubchem_synonyms <- function(identifier, namespace = "cid") {
  txt <- .pug_compound(identifier, namespace, "synonyms/TXT")
  s <- strsplit(txt, "\r?\n")[[1]]
  s[nzchar(s)]
}

#' @rdname pubchem_synonyms
#' @export
pubchem_conformers <- function(identifier, namespace = "cid") {
  txt <- .pug_compound(identifier, namespace, "conformers/TXT")
  s <- trimws(strsplit(txt, "\r?\n")[[1]])
  s[nzchar(s)]
}

#' @rdname pubchem_synonyms
#' @export
pubchem_conformer_sdf <- function(conformer, file = NULL) {
  txt <- .pug_rest(paste("conformers", utils::URLencode(conformer, reserved = TRUE),
                         "SDF", sep = "/"))
  if (is.null(file)) return(txt)
  writeLines(sub("\n$", "", txt), file)
  invisible(txt)
}

#' @rdname pubchem_synonyms
#' @export
pubchem_search <- function(identifier, namespace = "smiles",
                           type = c("fastsimilarity_2d", "fastsubstructure",
                                    "fastsuperstructure", "fastidentity"),
                           threshold = 90, max_records = 20) {
  type <- match.arg(type)
  query <- list(MaxRecords = as.integer(max_records))
  if (type == "fastsimilarity_2d") query$Threshold <- as.integer(threshold)
  txt <- tryCatch(.pug_compound(identifier, namespace, "cids/TXT", query = query,
                                prefix = paste0("compound/", type)),
                  pubchem_error = function(e) {
                    if (identical(e$code, "PUGREST.NotFound")) "" else stop(e)
                  })
  cids <- suppressWarnings(as.integer(strsplit(trimws(txt), "\\s+")[[1]]))
  cids[!is.na(cids)]
}

# ---- PUG REST ---------------------------------------------------------------

.pug_rest_url <- "https://pubchem.ncbi.nlm.nih.gov/rest/pug"

.pug_compound <- function(identifier, namespace, operation, query = list(),
                          prefix = "compound") {
  namespace <- match.arg(namespace, c("cid", "name", "smiles", "inchi", "inchikey"))
  if (namespace %in% c("cid", "inchikey")) {
    id <- paste(utils::URLencode(as.character(identifier), reserved = TRUE),
                collapse = ",")
    .pug_rest(paste(prefix, namespace, id, operation, sep = "/"),
              query = query)
  } else {
    if (length(identifier) != 1) {
      stop("PubChem: give one ", namespace, " at a time.", call. = FALSE)
    }
    .pug_rest(paste(prefix, namespace, operation, sep = "/"),
              body = stats::setNames(list(identifier), namespace), query = query)
  }
}

.pug_rest <- function(path, body = NULL, query = list()) {
  req <- httr2::req_url_path_append(httr2::request(.pug_rest_url), path)
  if (length(query)) req <- do.call(httr2::req_url_query, c(list(req), query))
  if (!is.null(body)) req <- do.call(httr2::req_body_form, c(list(req), body))
  req <- httr2::req_throttle(req, capacity = 5, fill_time_s = 1,
                             realm = "pubchem.ncbi.nlm.nih.gov")
  # PubChem answers overload and gateway problems with 429/500/502/503/504;
  # retry those with exponential backoff (1, 2, 4 s).
  req <- httr2::req_retry(req, max_tries = 4, is_transient = function(resp)
    httr2::resp_status(resp) %in% c(429L, 500L, 502L, 503L, 504L),
    backoff = function(i) 2^(i - 1))
  # Without a timeout a stalled connection blocks for 10 minutes (curl's
  # low-speed limit), as seen when PUG REST was unreachable.
  req <- httr2::req_timeout(req, 60)
  req <- httr2::req_error(req, is_error = function(resp) FALSE)
  resp <- httr2::req_perform(req)
  text <- httr2::resp_body_string(resp)
  status <- httr2::resp_status(resp)
  if (status >= 400) .pubchem_fault(status, text)
  text
}

.pubchem_fault <- function(status, text) {
  lines <- strsplit(text, "\r?\n")[[1]]
  field <- function(key) {
    v <- sub(paste0("^\\s*\"?", key, "\"?\\s*[:=]\\s*\"?"), "",
             grep(paste0("^\\s*\"?", key, "\"?\\s*[:=]"), lines, value = TRUE)[1])
    if (is.na(v)) NA_character_ else sub("\"?,?\\s*$", "", v)
  }
  code <- field("Code")
  msg <- field("Message")
  if (is.na(msg)) msg <- paste("HTTP", status)
  cnd <- structure(class = c("pubchem_error", "error", "condition"),
                   list(message = paste0("PubChem PUG REST: ", msg,
                                         if (!is.na(code)) paste0(" (", code, ")")),
                        call = NULL, code = code, status = status))
  stop(cnd)
}
