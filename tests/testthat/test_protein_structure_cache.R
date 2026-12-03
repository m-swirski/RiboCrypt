# CDS / translon structure cache (<ref>/protein_structures) and the viewer message.

make_cache <- function() {
  ref <- tempfile("ref"); dir.create(ref)
  af <- file.path(ref, "af"); dir.create(af)
  pdb <- c("ATOM      1  CA  MET A   1      11.104  13.207   2.100  1.00 91.50           C",
           "ATOM      2  CA  ALA A   2      12.104  13.207   2.100  1.00 45.00           C",
           "ATOM      3  CA  GLY A   3      13.104  13.207   2.100  1.00 72.00           C", "END")
  con <- gzfile(file.path(af, "AF-P00001-F1-model_v6.cif.gz"), "w"); writeLines(pdb, con); close(con)
  res <- data.table::data.table(transcript = "ENST00000000001", codon = 1:3, res = 1:3, aa_u = c("M", "A", "G"),
                                plddt = c(91.5, 45, 72), sse = c("c", "1", "2"), ca_nb10 = 1L,
                                tm = c("", "", ""), intramem = "", signal = c("yes", "", ""), transit = "",
                                topo = "", domain = c("", "Kinase", "Kinase"), region = "", coiled = "")
  fst::write_fst(res, file.path(ref, "res.fst"))
  sel <- data.frame(transcript = "ENST00000000001", gene = "GENE1", uniprot = "P00001",
                    af_file = "AF-P00001-F1-model_v6.cif.gz", n_res = 3, mean_plddt = 69.5)
  list(ref = ref, af = af, sel = sel)
}

test_that("build + lookup: files, index, version suffix, no overwrite", {
  x <- make_cache()
  idx <- build_cds_structure_cache(x$ref, x$sel, x$af, file.path(x$ref, "res.fst"))
  root <- file.path(x$ref, "protein_structures")
  expect_true(file.exists(file.path(root, "cds", "ENST00000000001.cif.gz")))
  expect_true(file.exists(file.path(root, "cds", "ENST00000000001.residues.tsv")))
  expect_true(dir.exists(file.path(root, "translons")))
  expect_equal(nrow(idx), 1L)
  expect_true(all(structure_cache_columns() %in% names(idx)))

  hit <- structure_cache_lookup(x$ref, "ENST00000000001.4")
  expect_length(hit, 1L)
  expect_match(names(hit), "GENE1")
  expect_equal(attr(hit, "rows")$gene, "GENE1")
  expect_length(structure_cache_lookup(x$ref, "ENST99999999999"), 0L)
  expect_length(structure_cache_lookup(tempfile(), "ENST00000000001"), 0L)

  # an existing structure file is never overwritten; other index rows are kept
  dest <- file.path(root, "cds", "ENST00000000001.cif.gz")
  writeLines("keep", dest)
  data.table::fwrite(rbind(data.table::fread(file.path(root, "index.csv"), colClasses = "character"),
                           data.table::data.table(id = "pep7", type = "translon", file = "translons/pep7.pdb"),
                           fill = TRUE), file.path(root, "index.csv"))
  build_cds_structure_cache(x$ref, x$sel, x$af, file.path(x$ref, "res.fst"))
  expect_equal(readLines(dest), "keep")
  idx2 <- data.table::fread(file.path(root, "index.csv"))
  expect_setequal(idx2$id, c("ENST00000000001", "pep7"))
})

test_that("residue tracks: one feature label per residue, empty fields are no feature", {
  x <- make_cache()
  build_cds_structure_cache(x$ref, x$sel, x$af, file.path(x$ref, "res.fst"))
  tr <- structure_residue_tracks(file.path(x$ref, "protein_structures", "cds", "ENST00000000001.residues.tsv"))
  expect_equal(tr$feature_labels, c("Signal peptide", "Kinase"))
  expect_equal(tr$feature, c(0L, 1L, 1L))
  expect_null(structure_residue_tracks(NA))
})

test_that("file formats for NGL", {
  expect_equal(structure_file_format("a/AF-1-model_v6.cif.gz"), list(ext = "cif", compressed = "gz"))
  expect_equal(structure_file_format("pep1_unrelaxed_rank_001_alphafold2_ptm_model_1_seed_000.pdb"),
               list(ext = "pdb", compressed = FALSE))
  expect_equal(structure_file_format("/tmp/structureabc.pdb")$ext, "pdb")
})

test_that("viewer message: coverage only when informative, features and default colouring", {
  x <- make_cache()
  build_cds_structure_cache(x$ref, x$sel, x$af, file.path(x$ref, "res.fst"))
  hit <- structure_cache_lookup(x$ref, "ENST00000000001")
  session <- shiny::MockShinySession$new()
  info <- structure_viewer_info("ENST00000000001", "ENST00000000001", names(hit), attr(hit, "rows"))
  expect_match(info$title, "GENE1")
  m <- structure_viewer_message(session, hit[[1]], names(hit), profile = c(0, 5, 2, 9),
                                residues = attr(hit, "residues")[[1]], info = info, n_res = 3L)
  expect_equal(m$coverage, c(0, 5, 2))   # trimmed to the residues (stop codon dropped)
  expect_equal(m$default_color, "ribo")
  expect_equal(m$ext, "cif"); expect_equal(m$compressed, "gz")
  expect_equal(m$features$labels, c("Signal peptide", "Kinase"))
  expect_match(m$ngl_url, "ngl\\.js$")
  expect_false(isTRUE(grepl(x$ref, m$url, fixed = TRUE)))  # the server path is never sent
  flat <- structure_viewer_message(session, hit[[1]], profile = rep(1, 1e6))
  expect_null(flat$coverage)
  expect_equal(flat$default_color, "plddt")
  # all colourings / styles are offered in the toolbar
  html <- as.character(structure_viewer_ui(shiny::NS("b")))
  for (v in c(names(structure_viewer_colorings()), names(structure_viewer_styles())))
    expect_match(html, paste0('value="', v, '"'), fixed = TRUE)
  expect_match(html, 'data-ready-input="b-structure_viewer_ready"', fixed = TRUE)
})

test_that("get_protein_structure prefers the cache (no online fetch)", {
  x <- make_cache()
  build_cds_structure_cache(x$ref, x$sel, x$af, file.path(x$ref, "res.fst"))
  gl <- data.table::data.table(value = "ENST00000000001", label = "GENE1", uniprot_id = "P00001")
  local_mocked_bindings(get_protein_structure_online = function(...) stop("online fetch must not run"))
  res <- get_protein_structure(gl, "ENST00000000001", "ENST00000000001", tempfile(),
                               file.path(x$ref, "protein_structure_predictions"), df = NULL,
                               customRegions = NULL, ref_folder = x$ref)
  expect_equal(attr(res, "selected"), res[[1]])
  expect_match(res[[1]], "protein_structures/cds/ENST00000000001.cif.gz$")
})

test_that("overlapping UniProt regions: the most specific label is shown", {
  f <- tempfile(fileext = ".tsv")
  data.table::fwrite(data.table::data.table(res = 1:4, aa = "A", plddt = 90, sse = "c", domain = NA_character_,
                                            region = c("Interaction with X", "Interaction with X|DNA-binding",
                                                       "Interaction with X|DNA-binding", "Interaction with X"),
                                            tm = NA, signal = NA, coiled = NA), f, sep = "\t", na = "")
  tr <- structure_residue_tracks(f)
  expect_equal(tr$feature_labels[tr$feature + 1L], c("Interaction with X", "DNA-binding", "DNA-binding",
                                                     "Interaction with X"))
})

make_mane <- function() {
  ref <- tempfile("ref"); dir.create(ref)
  mane <- file.path(ref, "protein_structure_predictions_mane")
  af <- file.path(mane, "alphafold_v6"); dir.create(af, recursive = TRUE); dir.create(file.path(mane, "tracks"))
  for (u in c("P00001", "P00002", "P00003")) writeLines("x", file.path(af, paste0("AF-", u, "-F1-model_v6.cif.gz")))
  writeLines("x", file.path(af, "AF-P00003-F2-model_v6.cif.gz"))
  data.table::fwrite(data.table::data.table(
    transcript = c("ENST00000000001", "ENST00000000002", "ENST00000000003", "ENST00000000004"),
    uniprot = c("P00001", "P00002", "P00003", "P00004"), match = c("exact", "aligned", "exact", "exact"),
    identity = 1, gene = c("G1", "G2", "G3", "G4")), file.path(mane, "tracks", "mane_map.csv"))
  data.table::fwrite(data.table::data.table(
    file = paste0("AF-", c("P00001", "P00002", "P00003", "P00003"), "-", c("F1", "F1", "F1", "F2"), "-model_v6.cif.gz"),
    uniprot = c("P00001", "P00002", "P00003", "P00003"), fragment = c("F1", "F1", "F1", "F2"),
    n_res = c(3L, 2L, 1400L, 1400L), mean_plddt = c(80, 70, 60, 60), error = NA),
    file.path(mane, "tracks", "af_models.tsv"), sep = "\t")
  res <- data.table::data.table(transcript = c(rep("ENST00000000001", 3), rep("ENST00000000002", 2)),
                                codon = c(1:3, 3:4), res = c(1:3, 1:2), aa_u = "A", plddt = 90, sse = "c",
                                ca_nb10 = 1L, tm = "", intramem = "", signal = "", transit = "", topo = "",
                                domain = c("", "D1", "D1", "", ""), region = "", coiled = "")
  fst::write_fst(res, file.path(mane, "tracks", "mane_residues.fst"))
  ref
}

test_that("MANE index: rows point to the models (no copies), shared residue fst, codon mapping", {
  ref <- make_mane()
  root <- file.path(ref, "protein_structures"); dir.create(root)
  data.table::fwrite(data.table::data.table(id = "ENST00000000001", type = "cds", file = "cds/keep.cif.gz"),
                     file.path(root, "index.csv"))
  idx <- build_mane_structure_index(ref)
  # existing row kept as it was; multi-fragment (P00003) and no-model (P00004) transcripts skipped
  expect_equal(idx[id == "ENST00000000001"]$file, "cds/keep.cif.gz")
  expect_setequal(idx$id, c("ENST00000000001", "ENST00000000002"))
  r2 <- idx[id == "ENST00000000002"]
  expect_equal(r2$file, "../protein_structure_predictions_mane/alphafold_v6/AF-P00002-F1-model_v6.cif.gz")
  expect_match(r2$source, "aligned")
  expect_false(dir.exists(file.path(root, "cds")))           # nothing copied
  expect_true(file.exists(file.path(root, "cds_residues.fst")))
  hit <- structure_cache_lookup(ref, "ENST00000000002.3")
  expect_length(hit, 1L)
  expect_true(file.exists(hit[[1]]))
  tr <- structure_residue_tracks(attr(hit, "residues")[[1]])
  expect_equal(tr$res, 1:2); expect_equal(tr$codon, 3:4)
  m <- structure_viewer_message(shiny::MockShinySession$new(), hit[[1]], profile = c(1, 2, 7, 9, 0),
                                residues = attr(hit, "residues")[[1]], n_res = 2L)
  expect_equal(m$coverage, c(7, 9))                           # residue 1 = codon 3
  # a second run adds nothing and keeps the residue file
  mt <- file.mtime(file.path(root, "cds_residues.fst"))
  idx2 <- build_mane_structure_index(ref)
  expect_equal(nrow(idx2), 2L)
  expect_equal(file.mtime(file.path(root, "cds_residues.fst")), mt)
})

test_that("translon index points to the legacy folders; lookup and ids read it first", {
  ref <- tempfile("ref"); pep <- file.path(ref, "protein_structure_predictions")
  m <- "_unrelaxed_rank_001_alphafold2_ptm_model_1_seed_000.pdb"
  dir.create(file.path(pep, "0"), recursive = TRUE); dir.create(file.path(pep, "3", "predictions"), recursive = TRUE)
  file.create(file.path(pep, "0", paste0("pep1", m)), file.path(pep, "3", "predictions", paste0("pep2", m)))
  idx <- build_translon_structure_index(ref)
  expect_setequal(idx$id, c("pep1", "pep2"))
  expect_equal(idx[id == "pep2"]$file, file.path("..", "protein_structure_predictions", "3", "predictions",
                                                 paste0("pep2", m)))
  expect_true(file.exists(file.path(pep, "0", paste0("pep1", m))))   # legacy files untouched
  expect_equal(normalizePath(pep_id_to_path("pep2", pep)),
               normalizePath(file.path(pep, "3", "predictions", paste0("pep2", m))))
  expect_setequal(translon_structure_ids(pep), c("pep1", "pep2"))
  hit <- structure_cache_lookup(ref, "pep1")
  info <- structure_viewer_info("pep1", NULL, names(hit), attr(hit, "rows"))
  expect_equal(info$title, "Predicted translon: pep1")
  expect_equal(nrow(build_translon_structure_index(ref)), 2L)          # idempotent
})
