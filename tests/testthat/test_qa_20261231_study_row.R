# Nightly QA 2026-12-31: the action dialog of a disome row of Data > Studies selected the monosome libraries of the
# study. Run lists: the experiment files of GSE145723 (2 Ribo-seq, 8 disome libraries).
mono <- c("SRR9604619", "SRR9604620")
disome <- c("SRR9604621", "SRR9604622", "SRR10493408", "SRR10493409", "SRR11142277", "SRR11142278", "SRR11142279", "SRR11142280")
row_meta <- function(with_disome = FALSE) {
  m <- data.table::data.table(Run = mono, study_accession = "GSE145723", BioProject = "PRJNA551384", SRAStudy = "SRP212162",
                              ScientificName = "Homo sapiens", LIBRARYTYPE = "RFP")
  if (with_disome) m <- rbind(m, data.table::data.table(Run = disome, study_accession = "GSE145723",
    BioProject = rep(c("PRJNA551384", "PRJNA590355", "PRJNA607999"), c(2, 2, 4)), SRAStudy = "SRP212162",
    ScientificName = "Homo sapiens", LIBRARYTYPE = "disome"))
  m
}
row_exps <- data.table::data.table(name = c("GSE145723-homo_sapiens", "GSE145723-homo_sapiens_disome"), organism = "Homo sapiens",
                                   libtypes = list("RFP", "disome"), samples = c(2L, 8L))
row_ctx <- function(name, metadata) rc_row_action_context("study_info-metadata", list(name = name, organism = "Homo sapiens"),
                                                          metadata, experiments = row_exps)

test_that("a disome row without curated libraries is blocked with a reason, never filled with the monosome runs", {
  x <- row_ctx("GSE145723-homo_sapiens_disome", row_meta())
  expect_length(x$runs, 0L)
  expect_equal(x$title, "GSE145723 · Homo sapiens · Disome · 8 libraries")
  expect_match(x$blocked, "Disome libraries of this experiment are not in the sample table", fixed = TRUE)
  expect_length(rc_row_action_targets(x)$targets, 0L)
  html <- as.character(rc_row_action_modal(x))
  expect_match(html, "<button[^>]*disabled[^>]*>[^<]*(<[^>]*>)*[^<]*Select this study")
  expect_false(grepl("open_in_", html, fixed = TRUE))
  mono_row <- row_ctx("GSE145723-homo_sapiens", row_meta())
  expect_setequal(mono_row$runs, mono); expect_null(mono_row$blocked)
})

test_that("with curated disome libraries each row holds exactly its own runs", {
  m <- row_meta(TRUE)
  expect_setequal(row_ctx("GSE145723-homo_sapiens_disome", m)$runs, disome)
  expect_setequal(row_ctx("GSE145723-homo_sapiens", m)$runs, mono)
  expect_equal(row_ctx("GSE145723-homo_sapiens_disome", m)$title, "GSE145723 · Homo sapiens · Disome · 8 libraries")
  expect_false("qc" %in% rc_row_action_targets(row_ctx("GSE145723-homo_sapiens_disome", m))$targets)   # QC opens an accession
  expect_true("qc" %in% rc_row_action_targets(row_ctx("GSE145723-homo_sapiens", m))$targets)
  # the link of a row reopens that row
  st <- rc_app_v2_state()
  links <- list()
  testthat::local_mocked_bindings(app_share_link_server = function(id, request, ...) links[[id]] <<- request)
  shiny::testServer(function(input, output, session) rc_row_actions_server(input, output, session, st, metadata = m, all_exp = row_exps), {
    for (nm in row_exps$name) {
      session$setInputs(rc_row_action = list(table = "study_info-metadata", cells = list(name = nm, organism = "Homo sapiens"), n = stats::runif(1)))
      r <- shiny::isolate(links$rc_row_share())
      expect_setequal(study_card_rows(r$study, m, r$organism)$Run, if (grepl("disome", nm)) disome else mono)
    }
  })
})

test_that("server: no action of the disome row reaches the selection, also after the monosome row; the link reopens it", {
  st <- rc_app_v2_state()
  shiny::testServer(function(input, output, session) {
    session$userData$ctx <- rc_row_actions_server(input, output, session, st, metadata = row_meta(), all_exp = row_exps)
  }, {
    click <- function(name) session$setInputs(rc_row_action = list(table = "study_info-metadata",
      cells = list(name = name, organism = "Homo sapiens"), n = stats::runif(1)))
    click("GSE145723-homo_sapiens")
    session$setInputs(open_in_select = 1)
    expect_setequal(unlist(st$request()$subset$groups), mono)
    before <- st$request()
    click("GSE145723-homo_sapiens_disome")
    for (b in c("open_in_select", "open_in_heatmap", "open_in_qc")) do.call(session$setInputs, stats::setNames(list(2), b))
    expect_identical(st$request(), before)
    x <- session$userData$ctx()
    r <- app_share_link_parse(app_share_link_url(study_share_request(x$experiment, x$organism)))$request
    expect_equal(r$study, "GSE145723-homo_sapiens_disome")
    expect_equal(nrow(study_card_rows(r$study, row_meta(), r$organism)), 0L)
  })
})

test_that("Studies table: every id of a study finds all its experiments, and the ids stay hidden", {
  m <- data.table::data.table(Run = c("a", "b", "c"), study_accession = c("GSE151959", "GSE151959", "PRJNA1"),
                              BioProject = c("PRJNA637897", "PRJNA637897", "PRJNA1"), SRAStudy = c("SRP266100", "SRP266100", NA))
  e <- data.table::data.table(name = c("GSE151959-escherichia_coli", "GSE151959-homo_sapiens", "PRJNA1-homo_sapiens", "all_merged-x"),
                              organism = "o", samples = 1:4)
  t <- rc_studies_table(e, m)
  expect_identical(t[, names(e), with = FALSE], e)
  expect_identical(which(grepl("PRJNA637897", t[["Other ids"]])), 1:2)
  expect_identical(t[["Other ids"]][3:4], c("", ""))
  expect_identical(rc_studies_table(e, NULL)[["Other ids"]], rep("", 4))
})
