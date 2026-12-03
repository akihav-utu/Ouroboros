#' Protein structures from UniProt, the PDB and AlphaFold DB
#'
#' A small client for three public services, with their own names:
#'
#' * `uniprot_search()`: UniProtKB search (the UniProt REST API,
#'   <https://www.uniprot.org/help/api>), e.g.
#'   `"hemoglobin alpha AND organism_id:9606 AND reviewed:true"`; returns
#'   UniProt's columns (Entry, Entry Name, Protein names, ...).
#' * `uniprot_entry()`: one UniProtKB entry (name, gene, organism, sequence,
#'   cross-references).
#' * `uniprot_pdb()`: the PDB structures cross-referenced by an entry, best
#'   first (X-ray and EM by resolution, then NMR and others).
#' * `rcsb_structure()`: a PDB entry from the RCSB PDB
#'   (<https://files.rcsb.org>), in PDB or mmCIF format (large entries exist
#'   only as mmCIF).
#' * `alphafold_structure()`: the AlphaFold DB model of a UniProt accession
#'   (<https://alphafold.ebi.ac.uk>); its B-factor column holds the per-residue
#'   confidence pLDDT (0-100).
#' * `uniprot_structure()`: a structure for a UniProt accession (or search
#'   text): the best cross-referenced PDB entry, or the AlphaFold model.
#'
#' Structures are kept as text (`ouroboros_structure`), so widgets made from
#' them work offline and in saved HTML. Show them with
#' [NGLVieweR_structure()]; save them with [write_structure()].
#'
#' @param query UniProt query text (UniProt query syntax).
#' @param fields UniProt result fields.
#' @param size Maximum number of results.
#' @param accession A UniProt accession (e.g. `"P69905"`). For
#'   `uniprot_structure()`, search text is also accepted; the first hit of
#'   `uniprot_search()` is used, with a message.
#' @param pdb_id A PDB ID (e.g. `"1A3N"`).
#' @param source `"pdb"` (experimental) or `"alphafold"` (predicted).
#' @param format `"pdb"` or `"cif"` (mmCIF).
#' @return `uniprot_search()`, `uniprot_pdb()`: data frames.
#'   `uniprot_entry()`: a `uniprot_entry` list. The structure functions: an
#'   `ouroboros_structure`, a list with `data` (the file text), `format`,
#'   `source`, `id`, `accession`, `title`, `chains` (chains of the UniProt
#'   protein, for PDB entries) and `plddt` (mean pLDDT, AlphaFold).
#' @references UniProt Consortium, UniProt: the Universal Protein
#'   Knowledgebase in 2025, Nucleic Acids Res. 53, D609 (2025).
#'   \doi{10.1093/nar/gkae1010}
#'
#'   H. M. Berman et al., The Protein Data Bank, Nucleic Acids Res. 28, 235
#'   (2000). \doi{10.1093/nar/28.1.235}
#'
#'   M. Varadi et al., AlphaFold Protein Structure Database in 2024: providing
#'   structure coverage for over 214 million protein sequences, Nucleic Acids
#'   Res. 52, D368 (2024). \doi{10.1093/nar/gkad1011}
#' @examples
#' \dontrun{
#' uniprot_search("hemoglobin alpha AND organism_id:9606 AND reviewed:true", size = 3)
#' head(uniprot_pdb("P69905"))
#' hb <- uniprot_structure("P69905")                       # best PDB entry
#' af <- uniprot_structure("P69905", source = "alphafold")  # AlphaFold model
#' NGLVieweR_structure(af)                                  # coloured by pLDDT
#' }
#' @export
uniprot_search <- function(query, fields = c("accession", "id", "protein_name",
                                             "gene_names", "organism_name", "length"),
                           size = 10) {
  txt <- .rest_get("https://rest.uniprot.org/uniprotkb/search", "UniProt",
                   query = list(query = query, fields = paste(fields, collapse = ","),
                                format = "tsv", size = as.integer(size)))
  if (!nzchar(trimws(txt))) return(data.frame())
  utils::read.delim(text = txt, sep = "\t", quote = "", check.names = FALSE,
                    stringsAsFactors = FALSE)
}

#' @rdname uniprot_search
#' @export
uniprot_entry <- function(accession) {
  j <- jsonlite::fromJSON(.rest_get(
    paste0("https://rest.uniprot.org/uniprotkb/", utils::URLencode(accession, reserved = TRUE),
           ".json"), "UniProt"), simplifyVector = FALSE)
  pd <- j$proteinDescription
  name <- if (!is.null(pd$recommendedName)) pd$recommendedName$fullName$value else
    if (length(pd$submissionNames)) pd$submissionNames[[1]]$fullName$value else NA_character_
  genes <- vapply(j$genes %||% list(), function(g) g$geneName$value %||% NA_character_, "")
  structure(list(accession = j$primaryAccession, id = j$uniProtkbId, name = name,
                 genes = genes, organism = j$organism$scientificName %||% NA_character_,
                 length = j$sequence$length %||% NA_integer_,
                 sequence = j$sequence$value %||% NA_character_,
                 pdb = .uniprot_pdb_table(j), json = j),
            class = "uniprot_entry")
}

#' @export
print.uniprot_entry <- function(x, ...) {
  cat("<uniprot_entry> ", x$accession, " (", x$id, "): ", x$name, "\n  ",
      paste(x$genes, collapse = ", "), "; ", x$organism, "; ", x$length,
      " residues; ", nrow(x$pdb), " PDB entries\n", sep = "")
  invisible(x)
}

#' @rdname uniprot_search
#' @export
uniprot_pdb <- function(accession) {
  e <- if (inherits(accession, "uniprot_entry")) accession else uniprot_entry(accession)
  e$pdb
}

#' @rdname uniprot_search
#' @export
rcsb_structure <- function(pdb_id, format = c("pdb", "cif")) {
  format <- match.arg(format)
  id <- toupper(pdb_id)
  url <- function(f) sprintf("https://files.rcsb.org/download/%s.%s", id, f)
  txt <- tryCatch(.rest_get(url(format), "RCSB PDB"), ouroboros_http_error = function(e) {
    if (format == "pdb" && identical(e$status, 404L)) NULL else stop(e)
  })
  if (is.null(txt)) {
    message("No PDB-format file for ", id, " (large entries exist only as mmCIF); ",
            "using mmCIF.")
    format <- "cif"
    txt <- .rest_get(url("cif"), "RCSB PDB")
  }
  .structure(txt, format, "RCSB PDB", id, title = .structure_title(txt, format))
}

#' @rdname uniprot_search
#' @export
alphafold_structure <- function(accession, format = c("pdb", "cif")) {
  format <- match.arg(format)
  pred <- jsonlite::fromJSON(.rest_get(
    paste0("https://alphafold.ebi.ac.uk/api/prediction/",
           utils::URLencode(accession, reserved = TRUE)), "AlphaFold DB"),
    simplifyVector = FALSE)
  if (!length(pred)) stop("AlphaFold DB has no model for ", accession, ".", call. = FALSE)
  p <- pred[[1]]
  url <- if (format == "pdb") p$pdbUrl else p$cifUrl
  txt <- tryCatch(.rest_get(url, "AlphaFold DB"), ouroboros_http_error = function(e) {
    if (identical(e$status, 403L)) {
      stop("AlphaFold DB refused the file download (HTTP 403) with User-Agent '",
           .user_agent(), "'. Set another one with options(Ouroboros.user_agent = ...), ",
           "or download ", url, " in a web browser and read it with read_structure().",
           call. = FALSE)
    }
    stop(e)
  })
  s <- .structure(txt, format, "AlphaFold DB", p$entryId %||% accession,
                  title = paste0("AlphaFold model of ", p$uniprotDescription %||% accession,
                                 " (", accession, ", v", p$latestVersion %||% "?", ")"))
  s$accession <- accession
  s$plddt <- p$globalMetricValue %||% NA_real_
  s
}

#' @rdname uniprot_search
#' @export
uniprot_structure <- function(accession, source = c("pdb", "alphafold"), pdb_id = NULL,
                              format = c("pdb", "cif")) {
  source <- match.arg(source)
  format <- match.arg(format)
  if (!.is_uniprot_accession(accession)) {
    hits <- uniprot_search(accession, size = 1)
    if (!nrow(hits)) stop("UniProt found nothing for \"", accession, "\".", call. = FALSE)
    message("Using UniProt ", hits$Entry[1], " (", hits$`Entry Name`[1], ": ",
            substr(hits$`Protein names`[1], 1, 60), "; ", hits$Organism[1],
            "). See uniprot_search() for other matches.")
    accession <- hits$Entry[1]
  }
  if (source == "alphafold") return(alphafold_structure(accession, format))
  chains <- character()
  if (is.null(pdb_id)) {
    refs <- uniprot_pdb(accession)
    if (!nrow(refs)) {
      stop("UniProt ", accession, " has no PDB structures; try source = \"alphafold\".",
           call. = FALSE)
    }
    pdb_id <- refs$pdb_id[1]
    chains <- refs$chains[[1]]
    message("Using PDB ", pdb_id, " (", refs$method[1],
            if (!is.na(refs$resolution[1])) paste0(", ", refs$resolution[1], " A"), "), the ",
            "best of ", nrow(refs), " entries; see uniprot_pdb().")
  }
  s <- rcsb_structure(pdb_id, format)
  s$accession <- accession
  s$chains <- chains
  s
}

#' Show and save protein structures
#'
#' `NGLVieweR_structure()` starts an NGLVieweR widget from an
#' `ouroboros_structure` ([uniprot_structure()]), a file path, or file text.
#' `read_structure()` reads a local PDB or mmCIF file (or text) into an
#' `ouroboros_structure`; AlphaFold DB files (an `AF-` file name or an
#' AlphaFold header) are recognised, and for PDB format the mean pLDDT is
#' taken from the CA atoms.
#' AlphaFold models are coloured by pLDDT (orange < 50, yellow 50-70, light
#' blue 70-90, dark blue > 90, the AlphaFold DB colours); other structures by
#' chain. Ligands are shown as ball-and-stick. `write_structure()` writes the
#' file.
#'
#' @param x An `ouroboros_structure`, or a file path or text (with `format`).
#' @param representation NGL representation of the polymer, e.g.
#'   `"cartoon"`, `"backbone"`, `"surface"`, `"licorice"`; `NULL` loads the
#'   structure without representations (e.g. under [addNormalMode()]).
#' @param color NGL colour scheme (e.g. `"chainname"`, `"sstruc"`,
#'   `"residueindex"`, `"bfactor"`, `"hydrophobicity"`), `"plddt"`, a colour
#'   name or hex code, or `NULL` for the default above.
#' @param ligands Show ligands (NGL selection `"ligand"`) as ball-and-stick.
#' @param param Further NGL parameters of the representation.
#' @param format File format for path or text input (`"pdb"`, `"cif"`);
#'   by default from the file extension, or guessed from the text.
#' @param file Output path.
#' @param width,height,elementId Passed to [NGLVieweR::NGLVieweR()].
#' @param material Material preset of the polymer representation, see
#'   [ngl_material()] (e.g. `"glass"`, `"glossy"`), or a list of NGL
#'   parameters; `param` overrides it.
#' @param orient,view,tilt,fill Starting orientation and zoom, as in
#'   [NGLVieweR_mole()] (three-quarter view from the principal axes of the
#'   atoms, filling 90 % of the viewer); `orient = FALSE` keeps the
#'   coordinate axes.
#' @return `NGLVieweR_structure()`: an NGLVieweR widget. `read_structure()`:
#'   an `ouroboros_structure`. `write_structure()`: `file`, invisibly.
#' @export
NGLVieweR_structure <- function(x, representation = "cartoon", color = NULL,
                                ligands = TRUE, param = list(), format = NULL,
                                width = NULL, height = NULL, elementId = NULL,
                                material = "default", orient = TRUE,
                                view = getOption("Ouroboros.view", "three-quarter"),
                                tilt = "auto", fill = getOption("Ouroboros.fill", 0.9)) {
  if (!inherits(x, "ouroboros_structure")) x <- read_structure(x, format = format)
  w <- .with_hook(NGLVieweR::NGLVieweR(x$data, format = x$format, width = width,
                                       height = height, elementId = elementId))
  at <- structure_atoms(x)
  w <- .finalise_view(.view_setup(w, at, orient, NULL, view, tilt, fill))
  if (is.null(representation)) return(w)
  w <- NGLVieweR::addRepresentation(w, representation, param = utils::modifyList(
    c(list(sele = "polymer"), .structure_colour(color, x$source)),
    .with_material(param, material)))
  if (ligands) {
    w <- NGLVieweR::addRepresentation(w, "ball+stick", param = list(
      sele = "ligand", colorScheme = "element"))
  }
  w
}

#' @rdname NGLVieweR_structure
#' @export
read_structure <- function(file, format = NULL) {
  txt <- paste(.read_text(file), collapse = "\n")
  path <- .is_file(file)
  # a gzip file (readLines() decompresses it): the format is the extension before .gz
  plain <- if (path) sub("\\.gz$", "", file, ignore.case = TRUE) else file
  fmt <- tolower(format %||% (if (path) .file_ext(plain) else
    if (grepl("^data_", txt)) "cif" else "pdb"))
  if (fmt == "mmcif") fmt <- "cif"
  if (fmt == "ent") fmt <- "pdb"
  if (!fmt %in% c("pdb", "cif")) {
    stop("read_structure: unknown format \"", fmt, "\"; use \"pdb\" or \"cif\".", call. = FALSE)
  }
  name <- if (path) basename(plain) else ""
  head <- substr(txt, 1, 5000)
  af <- grepl("^AF-", name) || grepl("ALPHAFOLD", toupper(head), fixed = TRUE)
  id <- if (af && grepl("^AF-", name)) sub("-model.*$", "", name) else
    sub("\\.(pdb|ent|cif|mmcif)$", "", name, ignore.case = TRUE)
  s <- .structure(txt, fmt, if (af) "AlphaFold DB" else "file", id,
                  title = .structure_title(txt, fmt))
  if (af && fmt == "pdb") {
    ca <- grep("^ATOM  .{6} CA ", strsplit(txt, "\n")[[1]], value = TRUE)
    if (length(ca)) s$plddt <- mean(as.numeric(substr(ca, 61, 66)))
  }
  s
}

#' @rdname NGLVieweR_structure
#' @export
write_structure <- function(x, file) {
  if (!inherits(x, "ouroboros_structure")) {
    stop("write_structure: 'x' must be an ouroboros_structure.", call. = FALSE)
  }
  writeLines(sub("\n$", "", x$data), file)
  invisible(file)
}

#' @export
print.ouroboros_structure <- function(x, ...) {
  n <- if (x$format == "pdb") sum(grepl("^(ATOM  |HETATM)", strsplit(x$data, "\n")[[1]])) else NA
  cat("<ouroboros_structure> ", x$source, " ", x$id,
      if (nzchar(x$accession %||% "")) paste0(" (UniProt ", x$accession, ")"), ", ",
      toupper(x$format), if (!is.na(n)) paste0(", ", n, " atoms"),
      if (!is.null(x$plddt) && !is.na(x$plddt)) sprintf(", mean pLDDT %.1f", x$plddt),
      if (length(x$chains)) paste0(", chains ", paste(x$chains, collapse = ",")),
      "\n  ", x$title, "\n", sep = "")
  invisible(x)
}

#' @export
as_molecule.ouroboros_structure <- function(x, ...) {
  if (x$format != "pdb") stop("as_molecule: only PDB-format structures.", call. = FALSE)
  read_pdb(x$data)
}

# ---- internal helpers -------------------------------------------------------

.ngl_schemes <- c("element", "chainname", "chainid", "chainindex", "sstruc", "residueindex",
                  "resname", "bfactor", "occupancy", "hydrophobicity", "electrostatic",
                  "atomindex", "modelindex", "entityindex", "entitytype", "moleculetype",
                  "partialcharge", "random", "uniform", "value", "volume", "densityfit",
                  "geoquality")

# NGL colour parameters: NULL = pLDDT for AlphaFold models, else by chain;
# "plddt"; an NGL colour scheme; or a colour name or hex code (uniform)
.structure_colour <- function(color, source = "") {
  if (is.null(color)) color <- if (identical(source, "AlphaFold DB")) "plddt" else "chainname"
  if (identical(color, "plddt")) {
    return(list(colorScheme = "bfactor",
                colorScale = I(c("#FF7D45", "#FFDB13", "#65CBF3", "#0053D6")),
                colorDomain = I(c(50, 90))))
  }
  if (color %in% .ngl_schemes) list(colorScheme = color) else list(color = color)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

.structure <- function(txt, format, source, id, title = "") {
  structure(list(data = txt, format = format, source = source, id = id,
                 accession = "", title = title, chains = character(), plddt = NA_real_),
            class = "ouroboros_structure")
}

.structure_title <- function(txt, format) {
  lines <- strsplit(substr(txt, 1, 20000), "\r?\n")[[1]]
  if (format == "pdb") {
    t <- trimws(substring(grep("^TITLE ", lines, value = TRUE), 11))
    return(paste(t, collapse = " "))
  }
  t <- grep("^_struct\\.title", lines, value = TRUE)
  if (!length(t)) return("")
  gsub("^_struct\\.title\\s+|^'|'$", "", trimws(t[1]))
}

.is_uniprot_accession <- function(x) {
  grepl("^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-[0-9]+)?$", x)
}

# PDB cross-references of a UniProt entry (parsed JSON), best first
.uniprot_pdb_table <- function(j) {
  refs <- Filter(function(r) identical(r$database, "PDB"), j$uniProtKBCrossReferences %||% list())
  if (!length(refs)) {
    return(data.frame(pdb_id = character(), method = character(), resolution = numeric(),
                      chains = I(list())))
  }
  prop <- function(r, k) {
    v <- Filter(function(p) identical(p$key, k), r$properties %||% list())
    if (length(v)) v[[1]]$value else NA_character_
  }
  method <- vapply(refs, prop, "", "Method")
  res <- suppressWarnings(as.numeric(sub("\\s*A$", "", vapply(refs, prop, "", "Resolution"))))
  ch <- lapply(vapply(refs, prop, "", "Chains"), function(s) {
    if (is.na(s)) return(character())
    unique(unlist(lapply(strsplit(s, ",\\s*")[[1]], function(p) strsplit(sub("=.*", "", p), "/")[[1]])))
  })
  out <- data.frame(pdb_id = vapply(refs, `[[`, "", "id"), method = method,
                    resolution = res, chains = I(ch), stringsAsFactors = FALSE)
  rank <- ifelse(method %in% c("X-ray", "EM") & !is.na(res), 0, 1)
  out <- out[order(rank, out$resolution, out$pdb_id), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# User-Agent sent with every request. AlphaFold DB's file server refuses
# (HTTP 403) the generic httr2/libcurl agent; a named client is accepted.
# Override with options(Ouroboros.user_agent = "...").
.user_agent <- function() {
  getOption("Ouroboros.user_agent",
            paste0("Ouroboros/", utils::packageVersion("Ouroboros"), " (R package)"))
}

# GET with throttling and retries; errors are 'ouroboros_http_error'
.rest_get <- function(url, service, query = list()) {
  req <- httr2::req_user_agent(httr2::request(url), .user_agent())
  if (length(query)) req <- do.call(httr2::req_url_query, c(list(req), query))
  req <- httr2::req_throttle(req, capacity = 5, fill_time_s = 1,
                             realm = httr2::url_parse(url)$hostname)
  req <- httr2::req_retry(req, max_tries = 4, is_transient = function(resp)
    httr2::resp_status(resp) %in% c(429L, 500L, 502L, 503L, 504L),
    backoff = function(i) 2^(i - 1))
  req <- httr2::req_timeout(req, 60)
  req <- httr2::req_error(req, is_error = function(resp) FALSE)
  resp <- httr2::req_perform(req)
  status <- httr2::resp_status(resp)
  text <- httr2::resp_body_string(resp)
  if (status >= 400) {
    msg <- tryCatch({
      j <- jsonlite::fromJSON(text, simplifyVector = TRUE)
      paste(unlist(j$messages %||% j$message %||% j$detail), collapse = "; ")
    }, error = function(e) "")
    if (!nzchar(msg)) msg <- paste("HTTP", status)
    stop(structure(class = c("ouroboros_http_error", "error", "condition"),
                   list(message = paste0(service, ": ", msg, " (HTTP ", status, ", ", url, ")"),
                        call = NULL, status = as.integer(status), service = service)))
  }
  text
}
