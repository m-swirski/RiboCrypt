# Translons / proteins without a structure model show "Structure not computed yet" / "Structure
# not available" instead of an empty viewer or an error (Håkon 2026-12-11, strict translon tables).

# Reference folder with: one indexed translon model (pep1), one legacy-folder model (ncRNA_pep2),
# and a linker that also lists pep3 (no model) and a coordinate without peptide id.
structure_test_ref <- function(linker = TRUE, linker_cols = c("ID", "coordinates", "extra")) {
  ref <- tempfile("ref")
  pep_dir <- file.path(ref, "protein_structure_predictions")
  dir.create(file.path(pep_dir, "0"), recursive = TRUE)
  dir.create(file.path(ref, "protein_structures", "translons"), recursive = TRUE)
  dir.create(file.path(ref, "predicted_translons"))
  writeLines("ATOM", file.path(ref, "protein_structures", "translons", "pep1.pdb"))
  writeLines("ATOM", file.path(pep_dir, "0", "ncRNA_pep2_unrelaxed_rank_001_alphafold2_ptm_model_1_seed_000.pdb"))
  index <- data.table::data.table(id = "pep1", type = "translon", transcript = NA, gene = NA, uniprot = NA,
                                  file = "translons/pep1.pdb", format = "pdb", n_res = "20", mean_plddt = NA,
                                  source = "test", residues = NA, residues_from = NA, residues_to = NA)
  data.table::fwrite(index, file.path(ref, "protein_structures", "index.csv"))
  if (linker) {
    dt <- data.table::data.table(ID = c("pep1", "ncRNA_pep2", "pep3", NA),
                                 coordinates = c("1:10-30:+", "2:10-30:-", "3:10-30:+", "4:10-30:+"),
                                 extra = 1:4)
    fst::write_fst(dt[, linker_cols, with = FALSE],
                   file.path(ref, "predicted_translons", "predicted_translons_with_sequence_pep_linker.fst"))
  }
  list(ref = ref, pep_dir = pep_dir)
}

test_that("translon_structure_available: model / no model / no ID", {
  r <- structure_test_ref()
  expect_true(translon_structure_available("pep1", r$pep_dir))         # indexed model
  expect_true(translon_structure_available("ncRNA_pep2", r$pep_dir))   # legacy folder model
  expect_false(translon_structure_available("pep3", r$pep_dir))        # ID without model
  expect_false(translon_structure_available("pep99", r$pep_dir))
  for (id in list(NA_character_, "", NULL, character())) expect_false(translon_structure_available(id, r$pep_dir))
  # species without any structure folder
  expect_false(translon_structure_available("pep1", file.path(tempfile("none"), "protein_structure_predictions")))
})

test_that("translon_structure_from_linker: (a) model, (b) ID without model, (c) no ID / no linker", {
  r <- structure_test_ref()
  p <- suppressMessages(translon_structure_from_linker("1:10-30:+", r$ref, r$pep_dir))
  expect_true(structure_paths_available(p))
  expect_match(p[1], "pep1.pdb$")
  p2 <- suppressMessages(translon_structure_from_linker("2:10-30:-", r$ref, r$pep_dir))
  expect_match(p2[1], "ncRNA_pep2_unrelaxed")
  out <- function(...) { res <- NULL; utils::capture.output(res <- suppressMessages(translon_structure_from_linker(...))); res }
  expect_identical(out("3:10-30:+", r$ref, r$pep_dir), "")       # pep3: no model
  expect_identical(out("4:10-30:+", r$ref, r$pep_dir), "")       # coordinate with NA ID
  expect_identical(out("9:1-3:+", r$ref, r$pep_dir), "")         # not in linker
  expect_identical(out(character(), r$ref, r$pep_dir), "")
  expect_identical(out(NA_character_, r$ref, r$pep_dir), "")
  no_id <- structure_test_ref(linker_cols = c("coordinates", "extra"))
  expect_identical(out("1:10-30:+", no_id$ref, no_id$pep_dir), "")  # linker without ID column
  no_linker <- structure_test_ref(linker = FALSE)
  expect_identical(out("1:10-30:+", no_linker$ref, no_linker$pep_dir), "")
  bad <- structure_test_ref(linker = FALSE)
  writeLines("not fst", file.path(bad$ref, "predicted_translons", "predicted_translons_with_sequence_pep_linker.fst"))
  expect_identical(out("1:10-30:+", bad$ref, bad$pep_dir), "")
  # old two-column linker still works
  old <- structure_test_ref(linker_cols = c("ID", "coordinates"))
  expect_match(out("1:10-30:+", old$ref, old$pep_dir)[1], "pep1.pdb$")
})

test_that("missing-structure text and panel", {
  expect_equal(structure_missing_text("T12")$title, "Structure not computed yet")
  expect_equal(structure_missing_text("TC3")$title, "Structure not computed yet")
  expect_equal(structure_missing_text("pep3")$title, "Structure not computed yet")
  expect_equal(structure_missing_text("ncRNA_pep3")$title, "Structure not computed yet")
  expect_equal(structure_missing_text("ENST00000646664")$title, "Structure not available")
  expect_match(structure_missing_text("ENST00000646664")$detail, "ENST00000646664", fixed = TRUE)
  expect_equal(structure_missing_text(NULL)$title, "Structure not available")
  expect_false(structure_paths_available(character()))
  expect_false(structure_paths_available(""))
  expect_false(structure_paths_available(c(a = NA_character_, b = "/nonexistent/x.pdb")))
  r <- structure_test_ref()
  model <- file.path(r$ref, "protein_structures", "translons", "pep1.pdb")
  expect_true(structure_paths_available(c("", model)))

  session <- list(ns = shiny::NS("p"))
  missing <- htmltools::renderTags(protein_struct_plot_internal("T12", session, ""))$html
  expect_match(missing, "Structure not computed yet", fixed = TRUE)
  expect_match(missing, "p-dynamicClose", fixed = TRUE)
  expect_false(grepl("data-ready-input", missing, fixed = TRUE))  # the viewer never asks for a file
  cds <- htmltools::renderTags(protein_struct_plot_internal("ENST1", session, character()))$html
  expect_match(cds, "Structure not available", fixed = TRUE)
  shown <- htmltools::renderTags(protein_struct_plot_internal("T12", session, c(pep1 = model)))$html
  expect_match(shown, "data-ready-input", fixed = TRUE)                 # unchanged viewer
  expect_false(grepl("Structure not computed yet", shown, fixed = TRUE))
})

test_that("translon card: Structure button with a model, message without", {
  row <- translon_prepare_table(data.table::data.table(ensembl_tx_name = "ENST1", ensembl_gene_id = "ENSG1",
    external_gene_name = "ATF4", type = "uORF", F1 = 8, F2 = 1, F3 = 1, ORFScores = 3, start_codons = "CTG",
    coordinates = "1:100-120:+", sequence_AA = "MAAAAA*"))
  ns <- shiny::NS("t")
  with_model <- htmltools::renderTags(translon_card_body(row, translon_evidence_items(row), NULL, NULL, ns,
                                                         structure = TRUE))$html
  expect_match(with_model, "t-jump_structure", fixed = TRUE)
  expect_false(grepl("Structure not computed yet", with_model, fixed = TRUE))
  without <- htmltools::renderTags(translon_card_body(row, translon_evidence_items(row), NULL, NULL, ns))$html
  expect_false(grepl("t-jump_structure", without, fixed = TRUE))
  expect_match(without, "Structure not computed yet", fixed = TRUE)
})
