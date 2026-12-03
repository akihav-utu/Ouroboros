# Offline -------------------------------------------------------------------

test_that("UniProt accessions are recognised", {
  expect_true(all(.is_uniprot_accession(c("P69905", "Q9Y6K9", "A0A023GPI8", "P69905-2"))))
  expect_false(any(.is_uniprot_accession(c("HBA_HUMAN", "hemoglobin", "1A3N", "p69905"))))
})

test_that("PDB cross-references are parsed and ranked", {
  tab <- .uniprot_pdb_table(toy_uniprot_json())
  expect_identical(tab$pdb_id, c("3XRY", "2XRY", "1NMR"))
  expect_identical(tab$resolution, c(1.5, 2.1, NA))
  expect_identical(tab$chains[[2]], c("A", "C"))
  expect_identical(nrow(.uniprot_pdb_table(list())), 0L)
})

test_that("read_structure reads PDB text and recognises AlphaFold files", {
  pdb <- write_pdb(water())
  s <- read_structure(pdb)
  expect_s3_class(s, "ouroboros_structure")
  expect_identical(c(s$format, s$source), c("pdb", "file"))
  expect_identical(nrow(as_molecule(s)), 3L)

  f <- file.path(tempdir(), "AF-P00000-F1-model_v6.pdb")
  writeLines(toy_alphafold_pdb(), f)
  af <- read_structure(f)
  expect_identical(c(af$source, af$id), c("AlphaFold DB", "AF-P00000-F1"))
  expect_equal(af$plddt, mean(c(40, 80, 95)))
  expect_match(af$title, "ALPHAFOLD")
  expect_output(print(af), "mean pLDDT 71.7")
  unlink(f)

  expect_identical(read_structure("data_test\n_cell.length_a 1\n")$format, "cif")
  expect_error(read_structure(pdb, format = "xyz"), "unknown format")
})

test_that("NGLVieweR_structure colours AlphaFold models by pLDDT", {
  rep_par <- function(w, i) w$x$structures[[1]]$addRepresentation$values[[i]]
  af <- read_structure(paste(toy_alphafold_pdb(), collapse = "\n"))
  w <- NGLVieweR_structure(af)
  expect_s3_class(w, "NGLVieweR")
  p <- w$x$structures[[1]]$addRepresentation
  expect_identical(p$type[[1]], "cartoon")
  expect_identical(p$values[[1]]$colorScheme, "bfactor")
  expect_identical(as.numeric(p$values[[1]]$colorDomain), c(50, 90))
  expect_identical(p$values[[2]]$sele, "ligand")

  w2 <- NGLVieweR_structure(write_pdb(water()), representation = "licorice",
                            ligands = FALSE, param = list(opacity = 0.5))
  p2 <- w2$x$structures[[1]]$addRepresentation
  expect_identical(p2$values[[1]]$colorScheme, "chainname")
  expect_identical(p2$values[[1]]$opacity, 0.5)
  expect_length(p2$type, 1L)
  expect_identical(NGLVieweR_structure(af, color = "sstruc")$x$structures[[1]]$
                     addRepresentation$values[[1]]$colorScheme, "sstruc")
})

test_that("write_structure round-trips the file text", {
  s <- read_structure(paste(toy_alphafold_pdb(), collapse = "\n"))
  f <- tempfile(fileext = ".pdb")
  write_structure(s, f)
  expect_identical(readLines(f), toy_alphafold_pdb())
  expect_error(write_structure("x", f), "ouroboros_structure")
  unlink(f)
})

test_that("uniprot_structure picks the best PDB entry (mocked services)", {
  local_mocked_bindings(
    uniprot_pdb = function(accession) .uniprot_pdb_table(toy_uniprot_json()),
    rcsb_structure = function(pdb_id, format) .structure("ATOM", format, "RCSB PDB", pdb_id)
  )
  expect_message(s <- uniprot_structure("P00000"), "3XRY")
  expect_identical(c(s$id, s$accession), c("3XRY", "P00000"))
  expect_identical(s$chains, "B")
  s2 <- uniprot_structure("P00000", pdb_id = "2XRY")
  expect_identical(s2$id, "2XRY")
})

test_that("alphafold_structure explains a refused download (mocked)", {
  local_mocked_bindings(.rest_get = function(url, service, query = list()) {
    if (grepl("/api/", url)) {
      return('[{"entryId": "AF-P00000-F1", "pdbUrl": "https://example.org/AF.pdb",
               "cifUrl": "https://example.org/AF.cif"}]')
    }
    stop(structure(class = c("ouroboros_http_error", "error", "condition"),
                   list(message = "refused", call = NULL, status = 403L)))
  })
  expect_error(alphafold_structure("P00000"), "read_structure")
})

# Online (skipped when the services are not reachable) -------------------------

test_that("UniProt search, entry and PDB cross-references (online)", {
  skip_if_no_service("https://rest.uniprot.org/uniprotkb/P69905.fasta", "UniProt")
  hits <- uniprot_search("hemoglobin alpha AND organism_id:9606 AND reviewed:true", size = 3)
  expect_true("P69905" %in% hits$Entry)
  e <- uniprot_entry("P69905")
  expect_identical(c(e$id, e$organism), c("HBA_HUMAN", "Homo sapiens"))
  expect_identical(e$length, 142L)
  expect_gt(nrow(e$pdb), 100)
  expect_output(print(e), "P69905")
})

test_that("RCSB PDB download (online)", {
  skip_if_no_service("https://files.rcsb.org/header/1A3N.pdb", "RCSB PDB")
  s <- rcsb_structure("1a3n")
  expect_identical(c(s$id, s$format), c("1A3N", "pdb"))
  expect_match(s$title, "HEMOGLOBIN", ignore.case = TRUE)
  expect_gt(nrow(as_molecule(s)), 4000)
})

test_that("AlphaFold DB model (online)", {
  skip_if_no_service("https://alphafold.ebi.ac.uk/api/prediction/P69905", "AlphaFold DB")
  s <- alphafold_structure("P69905")
  expect_identical(s$source, "AlphaFold DB")
  expect_match(s$id, "^AF-P69905-F1")
  expect_gt(nrow(as_molecule(s)), 1000)
  expect_gt(s$plddt, 90)
})

test_that("requests carry a named User-Agent", {
  expect_match(Ouroboros:::.user_agent(), "^Ouroboros/[0-9.]+ \\(R package\\)$")
  withr::local_options(Ouroboros.user_agent = "test-agent/1")
  expect_identical(Ouroboros:::.user_agent(), "test-agent/1")
})
