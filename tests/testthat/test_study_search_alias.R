# Nightly QA fix (fix/qa-dots-20261226)

test_that("a BioProject search of a GEO-named study finds its experiments (QA 2026-12-24)", {
  meta <- data.table::data.table(study_accession = "GSE151959", BioProject = "PRJNA637897", SRAStudy = "SRP266332",
                                 Run = c("SRR11945391", "SRR11945420"), ScientificName = c("Homo sapiens", "Escherichia coli"))
  exps <- c("GSE151959-escherichia_coli", "GSE151959-homo_sapiens", "PRJNA9-homo_sapiens")
  expect_identical(rc_study_search_key("PRJNA637897", meta, exps), "GSE151959")
  expect_identical(rc_study_search_key("SRP266332", meta, exps), "GSE151959")
  expect_identical(rc_study_search_key("prjna637897", meta, exps), "GSE151959")  # case of a typed query
  expect_identical(rc_study_search_key("GSE151959", meta, exps), "GSE151959")    # already in the names
  expect_true(all(grepl(rc_study_search_key("PRJNA637897", meta, exps), exps[1:2], fixed = TRUE)))  # both species rows
  # earlier behaviour kept: GEO -> BioProject-named experiments, unknown ids unchanged
  meta2 <- data.table::data.table(study_accession = "GSE1", BioProject = "PRJNA9", Run = "SRR1")
  expect_identical(rc_study_search_key("GSE1", meta2, "PRJNA9-Homo_sapiens"), "PRJNA9")
  expect_identical(rc_study_search_key("GSE1", meta2, character()), "PRJNA9")
  expect_identical(rc_study_search_key("GSE2", meta2, "PRJNA9-Homo_sapiens"), "GSE2")
  expect_identical(rc_study_search_key("GSE2", NULL, character()), "GSE2")
  expect_identical(rc_study_search_key("GSE1", data.table::data.table(Run = "SRR1"), character()), "GSE1")
  meta3 <- data.table::data.table(study_accession = "GSE3", BioProject = NA_character_, Run = "SRR3")
  expect_identical(rc_study_search_key("GSE3", meta3, character()), "GSE3")
})
