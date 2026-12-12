context("'Open in ...' jumps and table row actions (phase 3, T4)")
library(RiboCrypt)

meta <- data.table::data.table(
  Run = c("SRR14421803", "SRR14421804", "SRR5090936"), study_accession = c("PRJNA727298", "PRJNA727298", "GSE91068"),
  BioProject = c("PRJNA727298", "PRJNA727298", "PRJNA356775"),
  ScientificName = c("Homo sapiens", "Homo sapiens", "Saccharomyces cerevisiae"),
  CELL_LINE = c("HEK293", "HEK293", ""), TISSUE = c("kidney", "kidney", ""))

test_that("button group: fixed labels, order and ids", {
  html <- as.character(rc_open_in_ui(shiny::NS("x"), c("qc", "tracks", "select")))
  expect_match(html, 'id="x-open_in_qc"', fixed = TRUE)
  expect_match(html, "Open in Tracks", fixed = TRUE)
  # fixed order: Select, Tracks, ..., QC
  pos <- vapply(c("Open in Select", "Open in Tracks", "Open in QC"), function(l) regexpr(l, html, fixed = TRUE)[1], numeric(1))
  expect_true(all(diff(pos) > 0))
  expect_false(grepl("btn-danger", html, fixed = TRUE))
  expect_match(as.character(rc_open_in_ui(identity, "select", labels = c(select = "Select this study"))), "Select this study", fixed = TRUE)
  expect_error(rc_open_in_ui(identity, "nowhere"))
  expect_true(all(c("Open in Tracks", "Open in Heatmap", "Open in Meta-loci", "Open in Ortholog", "Open in QC", "Open in Select",
                    "Open in Translons") %in% rc_open_in_targets()$label))
})

test_that("requests of the jumps", {
  q <- rc_open_in_request("qc", run = "SRR14421803", organism = "Homo sapiens")
  expect_equal(q[c("level", "run", "organism")], list(level = "qc", run = "SRR14421803", organism = "Homo sapiens"))
  t <- rc_open_in_request("tracks", run = "SRR14421803", organism = "Homo sapiens", locus = "ATF4-ENSG00000128272")
  expect_equal(t$target, "browser"); expect_equal(t$subset$groups, list(Library = "SRR14421803"))
  h <- rc_open_in_request("heatmap", study = "PRJNA727298", runs = c("SRR14421803", "SRR14421804"), organism = "Homo sapiens",
                          locus = "ENST00000337304")
  expect_equal(h$target, "megabrowser"); expect_equal(names(h$subset$groups), "PRJNA727298"); expect_length(h$subset$groups[[1]], 2L)
  s <- rc_open_in_request("select", study = "PRJNA727298", runs = c("SRR14421803", "SRR14421804"), organism = "Homo sapiens")
  expect_equal(s$level, "select"); expect_equal(s$subset$label, "PRJNA727298")
  expect_equal(rc_open_in_request("qc", study = "PRJNA727298")$study, "PRJNA727298")
  expect_equal(rc_open_in_request("heatmap", locus = "ENST00000337304")$locus$id, "ENST00000337304")
  expect_null(rc_open_in_request("heatmap", locus = "ENST00000337304")$subset)
  expect_error(rc_open_in_request("tracks", run = "SRR1", organism = "Homo sapiens"), "No gene")
  expect_error(rc_open_in_request("select", runs = "SRR1"), "organism")
  expect_equal(rc_open_in_request("qc", run = "SRR1", from = "data")$from, "data")
})

test_that("row context: library, study, merged track, gene", {
  ctx <- RiboCrypt:::rc_row_action_context
  l <- ctx("sample_info-sample_info", list(Sample = "SRR14421803", Organism = "Homo sapiens"), meta)
  expect_equal(l$type, "library"); expect_equal(l$title, "SRR14421803 · HEK293 · PRJNA727298")
  expect_equal(l$organism, "Homo sapiens")
  g <- ctx("global-table", list(Run = "SRR5090936", grade = "A"), meta)
  expect_equal(g$title, "SRR5090936 · PRJNA356775"); expect_equal(g$organism, "Saccharomyces cerevisiae")
  # the id column is something else, but a cell is a Run of the metadata
  expect_equal(ctx("sample_info-sample_info", list(Sample = "SAMN1", Experiment = "SRR14421804"), meta)$id, "SRR14421804")
  expect_null(ctx("sample_info-sample_info", list(Sample = "SAMN1"), meta))
  s <- ctx("study_info-metadata", list(name = "PRJNA727298-homo_sapiens", organism = "Homo sapiens", samples = "16"), meta)
  expect_equal(s$type, "study"); expect_equal(s$runs, c("SRR14421803", "SRR14421804"))
  expect_equal(s$title, "PRJNA727298 · Homo sapiens · 2 libraries")
  expect_equal(RiboCrypt:::rc_row_action_targets(s)$labels, c(select = "Select this study"))
  m <- ctx("study_info-metadata", list(name = "all_merged-Homo_sapiens", organism = "Homo sapiens"), meta)
  expect_equal(m$type, "merged"); expect_length(RiboCrypt:::rc_row_action_targets(m)$targets, 0L)
  expect_equal(ctx("global-gene_table", list(gene = "ATF4"), meta)$type, "gene")
  expect_null(ctx("unknown-table", list(Run = "SRR1"), meta))
  expect_null(ctx("global-table", list(), meta))
})

test_that("modal: title, buttons by type, tip; client script registers the tables", {
  l <- RiboCrypt:::rc_row_action_context("sample_info-sample_info", list(Sample = "SRR14421803"), meta)
  html <- as.character(RiboCrypt:::rc_row_action_modal(l, filtered = 2L))
  expect_match(html, "SRR14421803 · HEK293 · PRJNA727298", fixed = TRUE)
  expect_match(html, "Open in QC", fixed = TRUE); expect_match(html, "Open in Tracks", fixed = TRUE)
  expect_match(html, "Use filtered rows as selection", fixed = TRUE)
  expect_match(html, "Tip: the search box above accepts any Run or study id.", fixed = TRUE)
  expect_false(grepl("Use filtered rows", as.character(RiboCrypt:::rc_row_action_modal(l)), fixed = TRUE))
  js <- RiboCrypt:::rc_row_actions_js()
  for (id in names(RiboCrypt:::rc_row_action_tables())) expect_match(js, id, fixed = TRUE)
  expect_match(js, "rc_row_action", fixed = TRUE)
  expect_match(as.character(RiboCrypt:::sample_info_ui("s")), "Click a row for actions", fixed = TRUE)
  expect_match(as.character(RiboCrypt:::study_info_ui("s")), "Click a row for actions", fixed = TRUE)
})

test_that("server: a row click opens the modal context and a jump button applies the request", {
  st <- RiboCrypt:::rc_app_v2_state()
  server <- function(input, output, session) {
    ctx <- RiboCrypt:::rc_row_actions_server(input, output, session, st, meta, data.table::data.table(name = "all_samples-Homo_sapiens"),
                                             NULL, c(default_gene_meta = "ATF4-ENSG00000128272"))
    output$type <- shiny::renderText(ctx()$type %||% "")
  }
  testthat::local_mocked_bindings(insertUI = function(...) NULL, showModal = function(...) NULL, removeModal = function(...) NULL,
                                  .package = "shiny")
  shiny::testServer(server, {
    session$setInputs(navbarID = "Samples")
    session$setInputs(rc_row_action = list(table = "sample_info-sample_info", cells = list(Sample = "SRR14421803"), n = 1))
    expect_equal(output$type, "library")
    session$setInputs(open_in_qc = 1)
    r <- st$request()
    expect_equal(r$level, "qc"); expect_equal(r$run, "SRR14421803")
    expect_equal(st$origin()$tab, "Samples")
    session$setInputs(rc_row_action = list(table = "study_info-metadata",
                                           cells = list(name = "PRJNA727298-homo_sapiens", organism = "Homo sapiens"), n = 2))
    session$setInputs(open_in_select = 1)
    expect_equal(st$request()$level, "select")
    expect_equal(st$subset()$groups, list(PRJNA727298 = c("SRR14421803", "SRR14421804")))
    session$setInputs(open_in_heatmap = 1)
    expect_equal(st$request()$target, "megabrowser"); expect_equal(st$request()$locus$id, "ATF4-ENSG00000128272")
  })
})

test_that("QC jump buttons use the names of the naming contract", {
  html <- as.character(RiboCrypt:::qc_explorer_ui("qc"))
  expect_match(html, "Open in Tracks", fixed = TRUE); expect_match(html, "Open study", fixed = TRUE)
  expect_false(grepl("Open in browser", html, fixed = TRUE))
})

test_that("QA 16/17: table accessibility script hides the scroll-body header copy, names filters, keyboard row actions", {
  js <- RiboCrypt:::rc_row_actions_js()
  expect_match(js, ".dataTables_scrollBody thead').attr('aria-hidden', 'true')", fixed = TRUE)
  expect_match(js, "'Filter ' + name", fixed = TRUE)
  expect_match(js, "'Open actions for '", fixed = TRUE)
  expect_match(js, "e.key !== 'Enter'", fixed = TRUE)
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for the syntax check")
  f <- tempfile(fileext = ".js"); writeLines(js, f)
  out <- suppressWarnings(system2(node, c("--check", shQuote(f)), stdout = TRUE, stderr = TRUE))
  expect_null(attr(out, "status"), info = paste(out, collapse = "\n"))
})
