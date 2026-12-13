# QA report 2026-12-13 (live 1.15.7): Meta-loci exports / empty cohorts, QC study arrival and
# collection scope note, Atlas label count and Run list.

qa13_metaloci_toy <- function(env = parent.frame()) {
  root <- tempfile("qa13_metaloci")
  coll <- file.path(root, "all_samples-Toy")
  dir <- file.path(coll, "meta_collection_tables")
  dir.create(dir, recursive = TRUE)
  set.seed(7)
  runs <- paste0("SRR", 1:6)
  for (a in c("TIS", "TTS")) {
    tab <- as.data.frame(matrix(as.numeric(rpois(60 * 6, 40)), 60, 6, dimnames = list(NULL, runs)))
    tab$SRR6 <- 0  # one library below any minimum
    fst::write_fst(tab, file.path(dir, sprintf("meta_collection_table_%s.fst", a)))
  }
  saveRDS(list(anchors = c("TIS", "TTS"), extension = 30), file.path(dir, "motif_params.rds"))
  withr::local_options(list(RiboCrypt.product_root = file.path(root, "stage"), RiboCrypt.product_root_first = FALSE),
                       .local_envir = env)
  withr::defer(unlink(root, recursive = TRUE), envir = env)
  df <- ORFik::ORFik.template.experiment()
  df@resultFolder <- coll
  list(df = df, runs = runs)
}

test_that("QA13-07: a Meta-loci query with no eligible library is a final validation state, not a session error", {
  toy <- qa13_metaloci_toy()
  skip_if_not(dir.exists(file.path(ORFik::resFolder(toy$df), "meta_collection_tables")))
  e <- metalocus_eligible(matrix(c(1, 2, 3, 4), 2), 1e9)
  expect_equal(e$n, 0L)
  expect_match(e$message, "No library has at least 1,000,000,000 P-sites")
  suppressWarnings(shiny::testServer(metalocus_server, args = list(subset = shiny::reactive(NULL), collection = shiny::reactive(toy$df)), {
    session$setInputs(source = "stored", motif = "TIS", window = c(-6L, 11L), normalise = "share", order_by = "anchor",
                      min_psites = 100, heatmap_mode = "frame", anchor = "start", max_loci = 500, tabs = "Libraries")
    expect_match(paste(as.character(output$summary$html), collapse = ""), "5 libraries in 1 group\\(s\\); 1 below the P-site minimum")
    expect_true(export_available())
    session$setInputs(min_psites = 1e9)  # an error here used to end the session (observer on result())
    expect_error(result(), "No library has at least", class = "shiny.silent.error")
    expect_error(output$summary, "No library has at least")
    expect_false(export_available())
    session$setInputs(min_psites = 100)  # recovers
    expect_match(paste(as.character(output$summary$html), collapse = ""), "5 libraries")
  }))
})

test_that("QA13-01: Groups side by side exports only a real comparison and reports input vs plotted libraries", {
  toy <- qa13_metaloci_toy()
  sub2 <- rc_subset(list(A = toy$runs[1:3], B = toy$runs[4:6]), "Toy", source = "manual", label = "two")
  suppressWarnings(shiny::testServer(metalocus_server, args = list(subset = shiny::reactive(NULL), collection = shiny::reactive(toy$df)), {
    session$setInputs(source = "stored", motif = "TIS", window = c(-6L, 11L), normalise = "share", order_by = "anchor",
                      min_psites = 100, heatmap_mode = "frame", anchor = "start", max_loci = 500, tabs = "Groups side by side")
    expect_false(export_available())  # one group: no comparison to export
    session$setInputs(tabs = "Merged per group")
    expect_true(export_available())
    counts <- metalocus_export_counts(result(), groups())
    expect_equal(unname(counts[c("libraries_in_selection", "libraries_below_psite_minimum", "libraries_plotted")]), c("6", "1", "5"))
  }))
  suppressWarnings(shiny::testServer(metalocus_server, args = list(subset = shiny::reactive(sub2), collection = shiny::reactive(toy$df)), {
    session$setInputs(source = "stored", motif = "TIS", window = c(-6L, 11L), normalise = "share", order_by = "anchor",
                      min_psites = 100, heatmap_mode = "frame", anchor = "start", max_loci = 500, tabs = "Groups side by side",
                      group_a = "B", group_b = "A", within_study = FALSE)
    expect_true(export_available())
    d <- export_data()
    expect_setequal(unique(d$group), c("A", "B", "B - A"))
    expect_equal(sum(d$group == "B - A"), 18L)
    expect_equal(unique(d[group == "B", libraries]), 2L)  # SRR6 is below the minimum
  }))
  prof <- data.table::data.table(group = factor("All"), position = 0:2, frame = 0:2, value = 1, libraries = 3L)
  expect_equal(nrow(metalocus_comparison_table(prof)), 3L)
})

test_that("QA13-06: the Run list export writes the plotted libraries when the page gives them", {
  runs <- data.table::data.table(Run = c("SRR1", "SRR2"), TISSUE = "(not stated)")
  expect_identical(rc_export_runs_table(runs), as.data.frame(runs))
  expect_equal(names(rc_export_runs_table(NULL)), "note")
  expect_equal(names(rc_export_runs_table(runs[0])), "note")
  rows <- data.table::data.table(Run = c("SRR1", "SRR2", "SRR2"), BioProject = "PRJ1", TISSUE = c("", NA, NA),
                                 INHIBITOR = c("chx", "", ""))
  rl <- census_run_list(rows, c("TISSUE", "INHIBITOR"))
  expect_equal(rl$Run, c("SRR1", "SRR2"))
  expect_equal(rl$TISSUE, rep("(not stated)", 2))
  expect_equal(rl$INHIBITOR, c("chx", "(not stated)"))
  expect_equal(rl$study, rep("PRJ1", 2))
})

test_that("QA13-05: the Atlas label caption does not count '(not stated)' as a label", {
  rows <- data.table::data.table(Run = c("SRR1", "SRR2"), BioProject = "PRJ1", TISSUE = "")
  note <- census_label_note(census_counts(rows, "TISSUE"), "tissue")
  expect_match(note, "^0 stated tissue labels; 2 libraries · 1 study without a tissue label")
  rows$TISSUE <- c("liver", "")
  expect_match(census_label_note(census_counts(rows, "TISSUE"), "tissue"), "^1 stated tissue label; 1 library")
  rows$TISSUE <- c("liver", "brain")
  expect_equal(census_label_note(census_counts(rows, "TISSUE"), "tissue"), "2 stated tissue labels. Bar label: libraries · studies.")
})

test_that("QA13-02: a study request by BioProject selects the QC study '<accession>-<organism>'", {
  tab <- data.table::data.table(Run = c("R1", "R2", "R3"), study = c("PRJNA231536-saccharomyces_cerevisiae", "GSE1-x", "GSE1-x"),
                                BioProject = c("PRJNA231536", "PRJNA9", "PRJNA9"))
  expect_equal(qc_resolve_study("PRJNA231536", tab), "PRJNA231536-saccharomyces_cerevisiae")
  expect_equal(qc_resolve_study("GSE1-x", tab), "GSE1-x")
  expect_equal(qc_resolve_study("PRJNA9", tab), "GSE1-x")
  expect_equal(qc_resolve_study("GSE1", tab), "GSE1-x")
  expect_null(qc_resolve_study("PRJNA0", tab))
  expect_null(qc_resolve_study(NULL, tab))
})

qa13_qc_fixture <- function(env = parent.frame()) {
  dir <- tempfile("qa13-qc-")
  dir.create(dir)
  withr::defer(unlink(dir, recursive = TRUE), envir = env)
  template <- ORFik::ORFik.template.experiment(as.temp = TRUE)
  template[[ncol(template) + 1L]] <- ""
  template[4, ncol(template)] <- "Run"
  template[1, 2] <- "all_samples-Qc_test"
  template[5:nrow(template), ncol(template)] <- paste0("SRRT", seq_len(nrow(template) - 4L))
  ORFik::save.experiment(template, file.path(dir, "all_samples-Qc_test.csv"))
  df <- ORFik::read.experiment(file.path(dir, "all_samples-Qc_test.csv"), validate = FALSE, output.env = new.env())
  runs <- as.character(df$Run)
  qc <- data.table::data.table(Run = runs, BioProject = rep(c("PRJNA1", "PRJNA2"), length.out = length(runs)),
                               study = rep(c("PRJNA1-qc_test", "GSE2-qc_test"), length.out = length(runs)),
                               LIBRARYTYPE = as.character(df$libtype), YEAR = 2020L)
  qc_file <- file.path(dir, "qc.csv")
  data.table::fwrite(qc, qc_file)
  withr::local_options(RiboCrypt.library_qc = qc_file, RiboCrypt.qc_frames = NULL,
                       RiboCrypt.qc_register_flags = NULL, RiboCrypt.qc_digestion = NULL, .local_envir = env)
  df
}

test_that("QA13-02/04: QC study arrivals select the study; Active subset without a subset says it shows all", {
  df <- qa13_qc_fixture()
  request <- shiny::reactiveVal(NULL)
  sent <- new.env()
  testthat::local_mocked_bindings(updateSelectizeInput = function(session, inputId, ..., selected = NULL)
    assign(inputId, selected, envir = sent), .package = "shiny")
  suppressWarnings(shiny::testServer(qc_explorer_server, args = list(
    subset = shiny::reactive(NULL), collection = shiny::reactive(df), metadata = NULL,
    browser_options = c(default_gene_meta = "GENEA"), request = request), {
    session$flushReact()
    assign("study", "untouched", envir = sent)
    request(rc_view_request("qc", study = "PRJNA1", organism = "Qc test"))
    session$flushReact()
    expect_equal(get("study", envir = sent), "PRJNA1-qc_test")
    session$setInputs(scope = "subset")
    expect_match(paste(as.character(output$collection_note$html), collapse = ""), "No active subset: showing all \\d+ libraries")
    session$setInputs(scope = "all")
    expect_false(grepl("No active subset", paste(as.character(output$collection_note$html), collapse = "")))
  }))
})
