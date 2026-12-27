# Studies table row lookup (nightly QA 2026-12-27, BUG 1): clicking the exact row of a GEO-named study
# said "No curated sample sheet" while the global search opened the same study fine. Fixtures A and B of
# the report, as toy metadata with the real accessions and runs (no stored data is read here).

qa_meta <- function() data.table::rbindlist(list(
  # Fixture A: Han 2020, GEO GSE145723 -> BioProject PRJNA551384 (the app's metadata has the 2 RFP runs)
  data.table::data.table(Run = c("SRR9604619", "SRR9604620"), study_accession = "GSE145723",
                         BioProject = "PRJNA551384", SRAStudy = "SRP212162", ScientificName = "Homo sapiens",
                         LIBRARYTYPE = "RFP", CONDITION = c("WT_1", "WT_2"), AUTHOR = "Han", YEAR = 2020L,
                         Study_Pubmed_id = 0L),
  # Fixture B: Wruck 2025, GEO GSE282964 -> BioProject PRJNA1191379
  data.table::data.table(Run = c("SRR31527392", "SRR31527395", "SRR31527396"), study_accession = "GSE282964",
                         BioProject = "PRJNA1191379", SRAStudy = "SRP547903", ScientificName = "Homo sapiens",
                         LIBRARYTYPE = "RFP", CONDITION = c("WT", "crosslinked_1", "crosslinked_2"),
                         AUTHOR = "Wruck", YEAR = 2025L, Study_Pubmed_id = 0L)))

qa_exps <- function() data.table::data.table(
  name = c("GSE145723-homo_sapiens", "GSE145723-homo_sapiens_disome", "GSE282964-homo_sapiens"),
  organism = "Homo sapiens", libtypes = list("RFP", "disome", "RFP"), samples = c(2L, 8L, 3L), author = "x")

test_that("a GEO-named experiment row resolves to the same rows as the global search (BUG 1)", {
  m <- qa_meta()
  for (fx in list(list(name = "GSE145723-homo_sapiens", id = "GSE145723", bp = "PRJNA551384",
                       runs = c("SRR9604619", "SRR9604620")),
                  list(name = "GSE282964-homo_sapiens", id = "GSE282964", bp = "PRJNA1191379",
                       runs = c("SRR31527392", "SRR31527395", "SRR31527396")))) {
    row_click <- study_card_rows(fx$name, m, "Homo sapiens")       # Data > Studies > row (experiment name)
    global <- study_card_rows(fx$id, m)                            # global search (study accession)
    expect_setequal(row_click$Run, fx$runs)
    expect_setequal(row_click$Run, global$Run)
    # the card is keyed to the same canonical study (BioProject) either way
    expect_identical(study_card_data(fx$name, m, organism = "Homo sapiens", extra = NULL)$id, fx$bp)
    expect_identical(study_card_data(fx$id, m, extra = NULL)$id, fx$bp)
    # the BioProject itself still resolves (the global drawer's own key)
    expect_setequal(study_card_rows(fx$bp, m)$Run, fx$runs)
  }
})

test_that("a disome row never resolves to the monosome libraries", {
  m <- qa_meta()
  expect_identical(nrow(study_card_rows("GSE145723-homo_sapiens_disome", m, "Homo sapiens")), 0L)
  expect_null(study_card_data("GSE145723-homo_sapiens_disome", m, organism = "Homo sapiens", extra = NULL))
  # with curated disome rows in the sheet, the disome row resolves to its OWN runs only
  m2 <- data.table::rbindlist(list(m, data.table::data.table(
    Run = c("SRR11142277", "SRR11142278"), study_accession = "GSE145723", BioProject = "PRJNA551384",
    SRAStudy = "SRP212162", ScientificName = "Homo sapiens", LIBRARYTYPE = "disome",
    CONDITION = c("WT_1", "WT_2"), AUTHOR = "Han", YEAR = 2020L, Study_Pubmed_id = 0L)))
  expect_setequal(study_card_rows("GSE145723-homo_sapiens_disome", m2, "Homo sapiens")$Run,
                  c("SRR11142277", "SRR11142278"))
  expect_setequal(study_card_rows("GSE145723-homo_sapiens", m2, "Homo sapiens")$Run,
                  c("SRR9604619", "SRR9604620", "SRR11142277", "SRR11142278"))  # the study, as the global search
})

test_that("experiment names are split into accession, organism and library type", {
  expect_identical(study_name_parts("GSE145723-homo_sapiens"),
                   list(study = "GSE145723", organism = "homo_sapiens", libtype = character()))
  expect_identical(study_name_parts("GSE145723-homo_sapiens_disome")$libtype, "disome")
  expect_identical(study_name_parts("PRJNA100-homo_sapiens_RNA-seq")$libtype, c("RNA", "RNA-seq"))
  expect_identical(study_name_parts("GSE1-homo_sapiens_x_sars_cov2_disome"),
                   list(study = "GSE1", organism = "homo_sapiens_x_sars_cov2", libtype = "disome"))
  # a name part that is not a library type stays in the organism part
  expect_identical(study_name_parts("GSE275336-homo_sapiens_modalities")$libtype, character())
  expect_identical(study_name_parts("all_samples-Homo_sapiens")$study, "all_samples")
})

test_that("an indexed experiment without a curated sheet is told apart from an unknown study", {
  m <- qa_meta(); e <- qa_exps()
  unknown <- as.character(study_card_missing_ui("GSE999999-homo_sapiens", e, m))
  expect_match(unknown, "No curated sample sheet")
  known <- as.character(study_card_missing_ui("GSE145723-homo_sapiens_disome", e, m))
  expect_false(grepl("No curated sample sheet", known))
  expect_match(known, "is in the app")
  expect_match(known, "Disome")
  expect_match(known, "8")                                   # its own library count
  expect_match(known, "geo/query/acc.cgi\\?acc=GSE145723")   # source link from the accession
  # the one available in-app action: an explicit link to the other experiment of this study
  expect_match(known, "Open GSE145723-homo_sapiens \\(Ribo-seq, 2 libraries\\)")
  expect_match(known, "open_study")
  expect_identical(study_card_siblings("GSE145723-homo_sapiens_disome", e, m)$name, "GSE145723-homo_sapiens")
  expect_null(study_card_siblings("GSE282964-homo_sapiens", e, m))   # no other experiment of that study
})

test_that("the sibling link opens that study card, and nothing else does", {
  m <- qa_meta(); e <- qa_exps()
  picked <- shiny::reactiveVal(list(id = "GSE145723-homo_sapiens_disome", organism = "Homo sapiens"))
  shiny::testServer(study_card_server, args = list(study = picked, metadata = m, experiments = e,
                                                   collections = "all_samples-Homo_sapiens"), {
    html <- as.character(output$card$html)
    expect_match(html, "is in the app")
    expect_null(session$returned$study_request())
    session$setInputs(open_study = "GSE145723-homo_sapiens")
    expect_identical(session$returned$study_request(), list(id = "GSE145723-homo_sapiens", organism = "Homo sapiens"))
  })
})
test_that("Studies row click opens the card of that row (page level)", {
  m <- qa_meta(); e <- qa_exps()
  shiny::testServer(study_info_server, args = list(all_exp = e, metadata = m), {
    session$setInputs(metadata_rows_selected = 1L)          # GSE145723-homo_sapiens (Ribo-seq)
    html <- as.character(output[["card-card"]]$html)
    expect_match(html, "PRJNA551384")                        # the canonical id, as the global search
    expect_false(grepl("No curated sample sheet", html))
    session$setInputs(metadata_rows_selected = 2L)          # GSE145723-homo_sapiens_disome
    html <- as.character(output[["card-card"]]$html)
    expect_match(html, "is in the app")
    expect_false(grepl("SRR9604619", html))                  # never the monosome runs
    # deselecting a row (click on the selected row) must not open an empty card
    session$setInputs(metadata_rows_selected = integer(0))
    expect_match(as.character(output[["card-card"]]$html), "is in the app")
  })
})
