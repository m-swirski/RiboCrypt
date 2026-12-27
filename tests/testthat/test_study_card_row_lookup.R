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

# the rendered card, "" when the card is closed (renderUI returned NULL)
qa_card_html <- function(out) {
  h <- as.character(out$html)
  if (!length(h)) "" else paste(h, collapse = "")
}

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
  # an unsuffixed row is the study's Ribo-seq experiment: it does not carry the disome libraries either
  # (nightly QA review 2026-12-27). The bare accession of the global search is the study, so it has all.
  expect_setequal(study_card_rows("GSE145723-homo_sapiens", m2, "Homo sapiens")$Run,
                  c("SRR9604619", "SRR9604620"))
  expect_setequal(study_card_rows("GSE145723", m2)$Run,
                  c("SRR9604619", "SRR9604620", "SRR11142277", "SRR11142278"))
})

test_that("experiment names are split into accession, organism and library type", {
  expect_identical(study_name_parts("GSE145723-homo_sapiens"),
                   list(study = "GSE145723", organism = "homo_sapiens", libtype = character()))
  # the suffix is reported as the canonical library type key (study_libtype_key()), case-insensitively
  expect_identical(study_name_parts("GSE145723-homo_sapiens_disome")$libtype, "DISOME")
  expect_identical(study_name_parts("GSE145723-homo_sapiens_DISOME")$libtype, "DISOME")
  expect_identical(study_name_parts("PRJNA100-homo_sapiens_RNA-seq")$libtype, "RNA")
  expect_identical(study_name_parts("GSE1-homo_sapiens_ssu")$libtype, "SSU")
  expect_identical(study_name_parts("GSE1-homo_sapiens_trisome")$libtype, "TRISOME")
  expect_identical(study_name_parts("GSE1-homo_sapiens_TI")$libtype, "TI")
  expect_identical(study_name_parts("GSE1-homo_sapiens_qti")$libtype, "QTI")
  expect_identical(study_name_parts("GSE1-homo_sapiens_x_sars_cov2_disome"),
                   list(study = "GSE1", organism = "homo_sapiens_x_sars_cov2", libtype = "DISOME"))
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
    r1 <- session$returned$study_request()
    expect_identical(r1$id, "GSE145723-homo_sapiens")
    expect_identical(r1$organism, "Homo sapiens")
    # clicking the same link again is a new request: an identical value would not fire the page
    # observer, so the card would not reopen (nightly QA review 2026-12-27)
    session$setInputs(open_study = "GSE282964-homo_sapiens")
    session$setInputs(open_study = "GSE145723-homo_sapiens")
    r3 <- session$returned$study_request()
    expect_identical(r3$id, r1$id)
    expect_false(identical(r1, r3))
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
    # deselecting the row closes its card (no empty card either; nightly QA review 2026-12-27)
    session$setInputs(metadata_rows_selected = integer(0))
    expect_false(grepl("is in the app", qa_card_html(output[["card-card"]])))
  })
})

# ---------------------------------------------------------------------------------------------
# Independent review 2026-12-27 (CODEX_REVIEW.md): membership through grading, species and modality
# enforcement, case, sibling navigation. Every test below fails on dd4c4b1 / e3c555f.
# ---------------------------------------------------------------------------------------------

# GSE282964 / PRJNA1191379 with both the monosome (RFP) and the disome rows of the same BioProject
qa_mixed <- function() data.table::rbindlist(list(
  data.table::data.table(Run = c("SRR31527392", "SRR31527395", "SRR31527396"), study_accession = "GSE282964",
                         BioProject = "PRJNA1191379", SRAStudy = "SRP547903", ScientificName = "Homo sapiens",
                         LIBRARYTYPE = "RFP", CONDITION = c("WT", "crosslinked_1", "crosslinked_2"),
                         AUTHOR = "Wruck", YEAR = 2025L, Study_Pubmed_id = 0L),
  data.table::data.table(Run = c("SRR31527391", "SRR31527393"), study_accession = "GSE282964",
                         BioProject = "PRJNA1191379", SRAStudy = "SRP547903", ScientificName = "Homo sapiens",
                         LIBRARYTYPE = "disome", CONDITION = c("WT", "crosslinked_1"),
                         AUTHOR = "Wruck", YEAR = 2025L, Study_Pubmed_id = 0L)))

qa_mixed_exps <- function() data.table::data.table(
  name = c("GSE282964-homo_sapiens", "GSE282964-homo_sapiens_disome"), organism = "Homo sapiens",
  libtypes = list("RFP", "disome"), samples = c(3L, 2L), author = "Wruck")

test_that("a disome card is graded, selected and opened in Heatmap with its own libraries only", {
  m <- qa_mixed(); e <- qa_mixed_exps()
  picked <- shiny::reactiveVal(list(id = "GSE282964-homo_sapiens_disome", organism = "Homo sapiens"))
  shiny::testServer(study_card_server, args = list(study = picked, metadata = m, experiments = e,
                                                   collections = "all_samples-Homo_sapiens"), {
    html <- as.character(output$card$html)
    # the quality strip has one square per library of the card: the monosome runs are not among them
    expect_setequal(unique(unlist(regmatches(html, gregexpr("SRR[0-9]+", html)))),
                    c("SRR31527391", "SRR31527393"))
    session$setInputs(use = 1)
    expect_setequal(unlist(session$returned$select_request()$subset$groups, use.names = FALSE),
                    c("SRR31527391", "SRR31527393"))
    session$setInputs(heatmap = 1)
    expect_setequal(unlist(session$returned$heatmap_request()$subset$groups, use.names = FALSE),
                    c("SRR31527391", "SRR31527393"))
  })
})

test_that("a study spread over two BioProjects keeps every run through grading", {
  m <- data.table::rbindlist(list(
    data.table::data.table(Run = c("SRR9604619", "SRR9604620"), study_accession = "GSE145723",
                           BioProject = "PRJNA551384", SRAStudy = "SRP212162", ScientificName = "Homo sapiens",
                           LIBRARYTYPE = "RFP", CONDITION = c("WT_1", "WT_2"), AUTHOR = "Han", YEAR = 2020L,
                           Study_Pubmed_id = 0L),
    data.table::data.table(Run = c("SRR11142277", "SRR11142278"), study_accession = "GSE145723",
                           BioProject = "PRJNA607999", SRAStudy = "SRP249186", ScientificName = "Homo sapiens",
                           LIBRARYTYPE = "RFP", CONDITION = c("siRNA_1", "siRNA_2"), AUTHOR = "Han", YEAR = 2020L,
                           Study_Pubmed_id = 0L)))
  e <- data.table::data.table(name = "GSE145723-homo_sapiens", organism = "Homo sapiens",
                              libtypes = list("RFP"), samples = 4L, author = "Han")
  all4 <- c("SRR9604619", "SRR9604620", "SRR11142277", "SRR11142278")
  expect_setequal(study_card_rows("GSE145723-homo_sapiens", m, "Homo sapiens")$Run, all4)
  picked <- shiny::reactiveVal(list(id = "GSE145723-homo_sapiens", organism = "Homo sapiens"))
  shiny::testServer(study_card_server, args = list(study = picked, metadata = m, experiments = e,
                                                   collections = "all_samples-Homo_sapiens"), {
    expect_setequal(unique(unlist(regmatches(as.character(output$card$html),
                                             gregexpr("SRR[0-9]+", as.character(output$card$html))))), all4)
    session$setInputs(use = 1)
    expect_setequal(unlist(session$returned$select_request()$subset$groups, use.names = FALSE), all4)
    # the recipe names both projects of the membership, not only the first
    expect_setequal(session$returned$select_request()$subset$recipe$filters$BioProject,
                    c("PRJNA551384", "PRJNA607999"))
  })
})

test_that("a species mismatch gives no rows, never the other species of the accession", {
  m <- qa_mixed(); e <- qa_mixed_exps()
  expect_identical(nrow(study_card_rows("GSE282964-mus_musculus", m)), 0L)
  expect_null(study_card_data("GSE282964-mus_musculus", m, extra = NULL))
  expect_match(as.character(study_card_missing_ui("GSE282964-mus_musculus", e, m)), "No curated sample sheet")
  expect_identical(nrow(study_card_rows("GSE282964", m, organism = "Mus musculus")), 0L)
  # a reference tag after the species is still that species (viral cross, release tag)
  expect_setequal(study_card_rows("GSE282964-homo_sapiens_x_sars_cov2", m)$Run,
                  c("SRR31527392", "SRR31527395", "SRR31527396"))
})

test_that("a malformed experiment name matches nothing, not the rows with an empty study id", {
  m <- data.table::copy(qa_mixed())
  data.table::set(m, i = 1L, j = "study_accession", value = "")
  expect_identical(nrow(study_card_rows("-homo_sapiens", m)), 0L)
  expect_identical(nrow(study_card_rows("-homo_sapiens_disome", m)), 0L)
  expect_identical(nrow(study_card_rows("   ", m)), 0L)
})

test_that("the modality filter normalises spelling and case and never passes a missing library type", {
  m <- qa_mixed()
  disome <- c("SRR31527391", "SRR31527393")
  mono <- c("SRR31527392", "SRR31527395", "SRR31527396")
  m_seq <- data.table::copy(m)[LIBRARYTYPE == "disome", LIBRARYTYPE := "Disome-seq"]
  expect_setequal(study_card_rows("GSE282964-homo_sapiens_disome", m_seq, "Homo sapiens")$Run, disome)
  expect_setequal(study_card_rows("GSE282964-homo_sapiens", m_seq, "Homo sapiens")$Run, mono)
  # a lowercase suffix is the same experiment, not an organism called "homo_sapiens_ssu"
  expect_identical(nrow(study_card_rows("GSE282964-homo_sapiens_ssu", m, "Homo sapiens")), 0L)
  expect_setequal(study_card_rows("gse282964-homo_sapiens_DISOME", m, "Homo sapiens")$Run, disome)
  # NA / empty / unknown library type is not this modality's sheet, but stays with the default experiment
  m_na <- data.table::copy(m)[LIBRARYTYPE == "disome", LIBRARYTYPE := NA_character_]
  expect_identical(nrow(study_card_rows("GSE282964-homo_sapiens_disome", m_na, "Homo sapiens")), 0L)
  expect_identical(nrow(study_card_rows("GSE282964-homo_sapiens", m_na, "Homo sapiens")), 5L)
  m_no <- data.table::copy(m)[, LIBRARYTYPE := NULL]
  expect_identical(nrow(study_card_rows("GSE282964-homo_sapiens_disome", m_no, "Homo sapiens")), 0L)
  expect_identical(nrow(study_card_rows("GSE282964-homo_sapiens_trisome", m, "Homo sapiens")), 0L)
  expect_identical(nrow(study_card_rows("GSE282964-homo_sapiens_QTI", m, "Homo sapiens")), 0L)
  expect_identical(study_libtype_key(c("disome-seq", "RNA-Seq", "40S", NA, "", "rfp")),
                   c("DISOME", "RNA", "SSU", NA, NA, "RFP"))
})

test_that("a lowercase accession resolves like the upper case one", {
  m <- qa_mixed(); e <- qa_mixed_exps()
  expect_setequal(study_card_rows("gse282964", m)$Run, study_card_rows("GSE282964", m)$Run)
  expect_setequal(study_card_rows("prjna1191379", m)$Run, study_card_rows("PRJNA1191379", m)$Run)
  expect_identical(nrow(study_card_rows("gse282964", m)), 5L)
  expect_identical(as.character(study_card_experiment("gse282964-homo_sapiens_disome", e)$name),
                   "GSE282964-homo_sapiens_disome")
  expect_false(grepl("No curated sample sheet",
                     as.character(study_card_missing_ui("gse282964-homo_sapiens_disome", e, m))))
})

test_that("siblings are the same study and the same reference, under any of its accessions", {
  m <- qa_mixed()
  e <- data.table::data.table(
    name = c("PRJNA1191379-homo_sapiens", "GSE282964-homo_sapiens_disome", "GSE282964-homo_sapiens_x_sars_cov2",
             "GSE282964-mus_musculus"),
    organism = c("Homo sapiens", "Homo sapiens", "Homo sapiens", "Mus musculus"),
    libtypes = list("RFP", "disome", "RFP", "RFP"), samples = c(3L, 2L, 3L, 1L), author = "Wruck")
  s <- study_card_siblings("GSE282964-homo_sapiens_disome", e, m)
  expect_identical(s$name, "PRJNA1191379-homo_sapiens")   # found through the BioProject, viral cross excluded
  expect_null(study_card_siblings("-homo_sapiens", e, m))
})

test_that("a card without a curated sample sheet can be closed", {
  m <- qa_meta(); e <- qa_exps()
  expect_match(as.character(study_card_missing_ui("GSE145723-homo_sapiens_disome", e, m)), "Close")
  expect_match(as.character(study_card_missing_ui("GSE999999-homo_sapiens", e, m)), "Close")
})

test_that("Close closes the card, the same row opens it again, and a link's card survives a cleared selection", {
  m <- qa_mixed(); e <- qa_mixed_exps()
  shiny::testServer(study_info_server, args = list(all_exp = e, metadata = m), {
    session$setInputs(metadata_rows_selected = 1L)
    expect_match(as.character(output[["card-card"]]$html), "PRJNA1191379")
    session$setInputs(`card-close` = 1)
    expect_false(grepl("PRJNA1191379", qa_card_html(output[["card-card"]])))
    session$setInputs(metadata_rows_selected = integer(0))   # the client echoes the cleared selection
    session$setInputs(metadata_rows_selected = 1L)           # the same row, clicked again
    expect_match(as.character(output[["card-card"]]$html), "PRJNA1191379")
  })
  # a card opened by a link / the global search belongs to no row: an empty selection leaves it open
  req <- shiny::reactiveVal(rc_view_request("data", study = "GSE282964", organism = "Homo sapiens"))
  shiny::testServer(study_info_server, args = list(all_exp = e, metadata = m, request = req), {
    session$setInputs(metadata_rows_selected = integer(0))
    expect_match(as.character(output[["card-card"]]$html), "PRJNA1191379")
  })
})
