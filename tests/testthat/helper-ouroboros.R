water <- function() {
  molecule(c("O", "H", "H"), x = c(0, 0, 0), y = c(0, 0.7572, -0.7572),
           z = c(0.1173, -0.4692, -0.4692), title = "water")
}

skip_if_no_pyscf <- function() {
  skip_if_not_installed("RPySCF")
  skip_if_not(isTRUE(RPySCF::pyscf_available()), "PySCF not available")
  # PySCF puts a checkpoint file for every SCF object in lib.param.TMPDIR;
  # it is removed only when Python shuts down, which reticulate does not do.
  # R's session temp directory is removed when R exits.
  lib <- RPySCF::pyscf_import("lib")
  if (!identical(lib$param$TMPDIR, tempdir())) lib$param$TMPDIR <- tempdir()
}

# PubChem reachability, probed once per test run with a real PUG REST request
# (a DNS check alone fails behind HTTP proxies).
.pubchem_state <- new.env()
skip_if_no_pubchem <- function() {
  skip_on_cran()
  if (is.null(.pubchem_state$ok)) {
    .pubchem_state$ok <- tryCatch({
      req <- httr2::request(
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/962/cids/TXT")
      httr2::resp_status(httr2::req_perform(httr2::req_timeout(req, 10))) == 200
    }, error = function(e) FALSE)
  }
  skip_if_not(.pubchem_state$ok, "PubChem PUG REST not reachable")
}

# A small synthetic cube (Bohr), values f(i, j, k) = i + 10 j + 100 k
toy_cube_text <- function() {
  vals <- outer(outer(1:2, 10 * (1:3), "+"), 100 * (1:4), "+")
  body <- unlist(lapply(1:2, function(i) unlist(lapply(1:3, function(j) {
    v <- sprintf("%13.5E", vals[i, j, ])
    vapply(split(v, ceiling(seq_along(v) / 6)), paste, "", collapse = "")
  }))))
  c("toy cube", "values i + 10 j + 100 k",
    sprintf("%5d%12.6f%12.6f%12.6f", 2, -1, -1, -1),
    sprintf("%5d%12.6f%12.6f%12.6f", 2, 0.5, 0, 0),
    sprintf("%5d%12.6f%12.6f%12.6f", 3, 0, 0.5, 0),
    sprintf("%5d%12.6f%12.6f%12.6f", 4, 0, 0, 0.5),
    sprintf("%5d%12.6f%12.6f%12.6f%12.6f", 1, 1, 0, 0, 0),
    sprintf("%5d%12.6f%12.6f%12.6f%12.6f", 1, 1, 0, 0, 1.4),
    body)
}

# Reachability of other web services, probed once per test run
.service_state <- new.env()
skip_if_no_service <- function(url, name) {
  skip_on_cran()
  if (is.null(.service_state[[name]])) {
    .service_state[[name]] <- tryCatch({
      req <- httr2::req_error(httr2::req_timeout(httr2::request(url), 10),
                              is_error = function(resp) FALSE)
      httr2::resp_status(httr2::req_perform(req)) == 200
    }, error = function(e) FALSE)
  }
  skip_if_not(.service_state[[name]], paste(name, "not reachable"))
}

skip_if_no_rdkit <- function() {
  skip_if_not_installed("reticulate")
  skip_if_not(isTRUE(tryCatch(reticulate::py_module_available("rdkit"),
                              error = function(e) FALSE)), "RDKit not available")
}

# A synthetic three-residue CA trace with an AlphaFold-style header;
# the B-factor column holds pLDDT-like values 40, 80 and 95.
toy_alphafold_pdb <- function() {
  c("HEADER    TEST MODEL",
    "TITLE     ALPHAFOLD MONOMER V2.0 PREDICTION FOR TEST PROTEIN",
    sprintf("ATOM  %5d  CA  %3s A%4d    %8.3f%8.3f%8.3f  1.00%6.2f           C",
            1:3, c("MET", "GLY", "ALA"), 1:3, c(0, 3.8, 7.6), 0, 0, c(40, 80, 95)),
    "END")
}

# A minimal UniProtKB JSON entry with three PDB cross-references
toy_uniprot_json <- function() {
  xref <- function(id, method, res, chains) {
    list(database = "PDB", id = id, properties = list(
      list(key = "Method", value = method), list(key = "Resolution", value = res),
      list(key = "Chains", value = chains)))
  }
  list(primaryAccession = "P00000", uniProtKBCrossReferences = list(
    xref("1NMR", "NMR", "-", "A=1-50"),
    xref("2XRY", "X-ray", "2.10 A", "A/C=1-141"),
    list(database = "EMBL", id = "X00000", properties = list()),
    xref("3XRY", "X-ray", "1.50 A", "B=1-141")))
}

# Runs the render hook with Node.js against a mock NGL stage
# (hook-mock.js) and returns what it did
run_hook <- function(w, mode = "") {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js not available")
  hook <- system.file("js", "ouroboros-hook.js", package = "Ouroboros")
  xf <- tempfile(fileext = ".json")
  writeLines(htmlwidgets:::toJSON(w$x), xf)
  out <- system2(node, c(shQuote(test_path("hook-mock.js")), shQuote(hook),
                         shQuote(xf), mode), stdout = TRUE)
  jsonlite::fromJSON(paste(out, collapse = ""), simplifyVector = FALSE)
}
