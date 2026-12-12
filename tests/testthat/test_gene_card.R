gene_card_fixture <- function(env = parent.frame()) {
  fx <- gbl_fixture(env)
  gene_by_library_build(fx$collection, fx$reference, fx$out, read_table = fx$read_table)
  fx$dt <- gene_by_library_read(fx$collection, "G1", lib_sizes = fx$sizes, option = fx$out)
  fx
}

test_that("library table joins by Run, drops libraries without metadata, hides grade D on request", {
  fx <- gene_card_fixture()
  meta <- fx$metadata[Run != fx$runs[12]][sample(.N)]  # shuffled; one library without metadata
  grades <- data.table::data.table(Run = fx$runs, grade = factor(c("D", rep("A", 11))))
  libs <- gene_card_libraries(fx$dt, meta, grades)
  expect_equal(nrow(libs), 10L)
  expect_equal(attr(libs, "n_no_metadata"), 1L)
  expect_equal(attr(libs, "n_grade_d"), 1L)
  expect_false(fx$runs[1] %in% libs$Run)
  expect_equal(libs$study, fx$metadata$BioProject[match(libs$Run, fx$metadata$Run)])
  expect_equal(unique(libs[study == "S4"]$group), "brain")
  expect_equal(unique(libs[study == "S4"]$inhibitor), "none stated")
  expect_equal(nrow(gene_card_libraries(fx$dt, meta, grades, hide_grade_d = FALSE)), 11L)
  rna <- data.table::copy(fx$metadata)[Run == fx$runs[2], LIBRARYTYPE := "RNA"]
  expect_equal(attr(gene_card_libraries(fx$dt, rna), "n_other_type"), 1L)
})

test_that("headline numbers are made over study medians", {
  fx <- gene_card_fixture()
  libs <- gene_card_libraries(fx$dt, fx$metadata)
  s <- gene_card_stats(libs, min_count = 10)
  per_study <- libs[, stats::median(cpm), by = study]$V1
  expect_equal(s$n_studies, 4L)
  expect_equal(s$median, stats::median(per_study))
  expect_equal(s$n_libraries, 12L)
  expect_equal(s$n_detected, sum(libs$cds >= 10))
  expect_equal(s$n_groups, 1L)          # only liver | HepG2 has 3 studies
  expect_true(is.na(s$tau))             # one group: tau not defined
  expect_equal(s$top_group, "liver | HepG2")
  expect_equal(gene_tau_label(0.1), "broad"); expect_equal(gene_tau_label(0.9), "specific"); expect_equal(gene_tau_label(NA), "not defined")
})

test_that("selection groups become study-median rows in the selection's order", {
  fx <- gene_card_fixture()
  libs <- gene_card_libraries(fx$dt, fx$metadata)
  sub <- rc_subset(list(late = fx$runs[7:12], early = fx$runs[1:6]), "Test species", label = "Split")
  sel <- gene_card_selection(libs, sub)
  expect_equal(sel$stats$group, c("late", "early"))
  expect_equal(sel$stats$n_studies, c(2L, 2L))
  expect_equal(sel$studies[group == "early" & study == "S1"]$value, stats::median(libs[study == "S1"]$cpm))
  expect_null(gene_card_selection(libs, NULL))
  expect_null(gene_card_selection(libs, rc_subset(list(x = "SRR_other"), "Test species")))
})

test_that("leader : CDS ratio is per study, split by inhibitor, with explicit reasons when missing", {
  fx <- gene_card_fixture()
  libs <- gene_card_libraries(fx$dt, fx$metadata)
  gene <- attr(fx$dt, "gene")
  r <- gene_card_ratio(libs, gene, "leaders", min_cds = 30)
  expect_null(r$message)
  expect_setequal(r$stats$group, c("chx", "harr", "none stated"))
  one <- libs[Run == fx$runs[4]]
  expect_equal(r$studies[study == "S2"]$value,
               stats::median(gene_region_ratio(libs[study == "S2"]$leaders, libs[study == "S2"]$cds, gene$utr5_len, gene$cds_len)))
  expect_match(gene_card_ratio(libs, gene, "leaders", min_cds = 1e9)$message, "No library")
  no_leader <- data.table::copy(gene)[, utr5_len := 0L]
  expect_match(gene_card_ratio(libs, no_leader, "leaders")$message, "no annotated leader")
  live <- data.table::copy(libs)[, leaders := NA_real_]
  expect_match(gene_card_ratio(live, gene, "leaders")$message, "precomputed product")
  expect_true(all(gene_card_is_initiation_inhibitor(c("harr", "chx_harr", "ltm")) == TRUE))
  expect_false(any(gene_card_is_initiation_inhibitor(c("chx", "frozen", "none stated", "chloram"))))
})

test_that("translons and orthologs of a gene", {
  dir <- withr::local_tempdir()
  path <- file.path(dir, "t.fst")
  fst::write_fst(data.frame(ensembl_gene_id = c("G1", "G1", "G2"), ensembl_tx_name = "T", type = c("uORF", "uoORF", "dORF"),
                            length = c(36L, 99L, 30L), F1 = c(80, 10, 1), F2 = c(10, 10, 1), F3 = c(10, 0, 1),
                            ORFScores = c(3, 9, 1), ID = c("pep1", "pep2", "pep3"), coordinates = "1:1-9:+"), path)
  t <- gene_card_translons(path, "g1")
  expect_equal(t$ID, c("pep2", "pep1"))  # by ORF score
  expect_equal(t$length_aa, c(32L, 11L))
  expect_equal(t$in_frame, c(0.5, 0.8))
  expect_equal(nrow(gene_card_translons(path, "G9")), 0L)
  expect_null(gene_card_translons(file.path(dir, "missing.fst"), "G1"))
  orth <- ortholog_read_table(data.frame(organism_1 = "Homo sapiens", gene_1 = "G1", organism_2 = "Mus musculus", gene_2 = "Mg1"))
  o <- gene_card_orthologs(orth, "Homo sapiens", c("G1", "ALPHA"))
  expect_equal(o$organism, "Mus musculus"); expect_equal(o$gene, "MG1")
  expect_null(gene_card_orthologs(orth, "Homo sapiens", "G2"))
  expect_null(gene_card_orthologs(NULL, "Homo sapiens", "G1"))
})

test_that("strip plot: selection rows first, boxes only from 3 studies, log axis in CPM units, phone is SVG too", {
  fx <- gene_card_fixture()
  libs <- gene_card_libraries(fx$dt, fx$metadata)
  studies <- libs[, .(n_libraries = .N, value = stats::median(cpm)), by = .(group, study)]
  stats <- gene_group_stats(studies)
  sel <- gene_card_selection(libs, rc_subset(list(mine = fx$runs[1:9]), "Test species", label = "Mine"))
  rows <- rc_strip_rows(stats, sel, only_boxes = FALSE)
  expect_equal(rows$kind, c("selection", "group", "group"))
  expect_equal(rc_strip_rows(stats, NULL, only_boxes = TRUE)$group, "liver | HepG2")
  expect_equal(nrow(rc_strip_rows(stats, NULL, max_rows = 1L, only_boxes = FALSE)), 1L)
  for (phone in c(FALSE, TRUE)) {
    p <- plotly::plotly_build(rc_study_strip_plot(studies, rows, sel, scale = "log", x_title = "CPM", is_cellphone = phone, source = "s"))
    types <- vapply(p$x$data, function(t) t$type, character(1))
    expect_true(all(types == "scatter"))  # no WebGL (Android null-gap bug)
    dots <- Filter(function(t) !is.null(t$customdata), p$x$data)[[1]]
    expect_equal(length(dots$x), nrow(studies) + nrow(sel$studies))
    expect_true(all(grepl("^(selection|group)\t", dots$customdata)))
    expect_equal(sort(unname(dots$x)), sort(log10(c(studies$value, sel$studies$value) + 1)))
    expect_equal(sum(vapply(p$x$layout$shapes, function(s) s$type == "rect", logical(1))), sum(rows$box))
    expect_equal(p$x$layout$xaxis$ticktext[1:2], c("0", "1"))
    expect_equal(length(p$x$layout$yaxis$tickvals), nrow(rows))
    expect_equal(p$x$layout$paper_bgcolor, "rgba(0,0,0,0)")
  }
  lin <- plotly::plotly_build(rc_study_strip_plot(studies, rows, sel, scale = "linear", zero_line = TRUE))
  expect_null(lin$x$layout$xaxis$ticktext)
  expect_true(any(vapply(lin$x$layout$shapes, function(s) s$type == "line" && identical(s$x0, 0), logical(1))))
  expect_s3_class(rc_study_strip_plot(studies, rows[0]), "plotly")
  expect_equal(rc_strip_log_ticks(950)$ticktext, c("0", "1", "10", "100", "1k"))
})

test_that("gene card server: gene from shared state, data by Run, jumps, selection overlay", {
  fx <- gene_card_fixture()
  df <- ORFik::ORFik.template.experiment()
  testthat::local_mocked_bindings(
    rc_collection_dir = function(df) fx$collection,
    collection_lib_sizes_file = function(dff) file.path(fx$collection, "QC_STATS", "libSizes_gene_mrna.rds"),
    qc_collection_data = function(df) list(table = data.table::data.table(Run = fx$runs, grade = factor(c("D", rep("A", 11))))),
    global_metrics_load = function(df, qc = NULL) data.table::data.table(Run = fx$runs, frame0 = 60, read_length_mode = 29, unique_pct = 80),
    ortholog_table_source = function(collection_dir = NULL) NULL)
  withr::local_options(RiboCrypt.gene_by_library = fx$out)
  gene <- shiny::reactiveVal(list(id = "ALPHA-G1", label = "ALPHA"))
  subset <- shiny::reactiveVal(NULL)
  shiny::testServer(gene_card_server, args = list(id = "gene_card", subset = subset, collection = shiny::reactive(df),
                                                   metadata = fx$metadata, gene = gene), {
    session$flushReact()
    expect_equal(current(), "G1")
    expect_equal(gene_row()$tx_name, "T1a")
    expect_equal(attr(counts(), "rc_product")$source, "precomputed")
    expect_equal(nrow(libs_all()), 12L)
    expect_equal(nrow(libs()), 11L)                      # grade D hidden by default
    session$setInputs(show_d = TRUE)
    expect_equal(nrow(libs()), 12L)
    expect_equal(stats()$n_studies, 4L)
    expect_null(selection())
    expect_match(output$title$html, "ALPHA")
    expect_match(output$tiles$html, "study medians")
    expect_match(output$jumps$html, "precomputed")
    # the shared gene changes -> the page follows
    gene(list(id = "BETA-G2", label = "BETA")); session$flushReact()
    expect_equal(current(), "G2")
    expect_equal(counts()$cds, unname(fx$counts$cds["T2", ]))
    # the page's own gene box writes the shared state
    session$setInputs(gene = "G3")
    expect_equal(current(), "G3")
    expect_equal(gene()$id, "G3-G3")
    # shared subset -> selection rows
    subset(rc_subset(list(a = fx$runs[1:3], b = fx$runs[4:6]), "Test species", label = "AB")); session$flushReact()
    expect_equal(selection()$stats$group, c("a", "b"))
    expect_equal(rows()$kind[1:2], c("selection", "selection"))
    # jumps
    session$setInputs(jump_megabrowser = 1)
    r <- session$returned$view_request()
    expect_true(is_rc_view_request(r)); expect_equal(r$target, "megabrowser"); expect_equal(r$locus$id, "T3")
    expect_equal(rc_subset_group_names(r$subset), c("a", "b"))
    session$setInputs(jump_browser = 1)
    expect_equal(session$returned$view_request()$target, "browser")
    session$setInputs(jump_ortholog = 1)
    expect_equal(session$returned$view_request()$target, "ortholog")
    session$setInputs(jump_metaloci = 1)
    expect_equal(session$returned$view_request()$level, "meta_loci")
    session$setInputs(jump_translons = 1)
    expect_equal(session$returned$view_request()$level, "translons")
    # a clicked study dot -> subset of its libraries in that group
    picked(list(kind = "group", group = "liver | HepG2", study = "S2"))
    session$setInputs(use_picked = 1)
    s <- session$returned$subset_out()
    expect_true(is_rc_subset(s)); expect_setequal(rc_subset_runs(s), fx$runs[4:6])
  })
})

test_that("gene card server: local collections are refused; UI has the tab value and no species picker", {
  ui <- as.character(gene_card_ui("gene_card"))
  expect_match(ui, 'data-value="gene_card"')
  expect_match(ui, "gene_card-expression")
  expect_match(ui, "gene_card-reco-table")
  expect_false(grepl("gene_card-gene", as.character(gene_card_ui("gene_card", gene_input = FALSE)), fixed = TRUE))
  expect_false(grepl("organism", ui, ignore.case = TRUE))
  df <- ORFik::ORFik.template.experiment()
  testthat::local_mocked_bindings(name = function(x) "local_private_collection", .package = "ORFik")
  shiny::testServer(gene_card_server, args = list(id = "gene_card", collection = shiny::reactive(df), metadata = data.frame(Run = "x")), {
    session$flushReact()
    expect_false(public())
    expect_match(output$notice$html, "public collections only")
    expect_error(genes())
  })
})

test_that("gene card level: URL grammar, link gene and requests beat the shared gene at start, then the last change wins (P1)", {
  r <- rc_view_request("gene_card", locus = "ALB")
  expect_equal(rc_view_request_tab(r), "gene_card")
  expect_equal(rc_view_request_url(r), "?level=gene_card&locus=ALB")
  back <- rc_view_request_from_url(list(level = "gene_card", locus = "ALB"), "")
  expect_equal(back$level, "gene_card"); expect_equal(back$locus$id, "ALB")
  expect_equal(rc_view_request_from_url(list(level = "gene_card"), "")$level, "gene_card")  # no gene: current gene
  expect_null(rc_view_request_from_url(list(), "#gene_card?gene=ALB"))                      # read by the page itself
  app <- paste(deparse(body(RiboCrypt_app)), collapse = "\n")
  expect_match(app, "share_gene_card", fixed = TRUE)
  expect_match(app, "level = \"gene_card\"", fixed = TRUE)

  fx <- gene_card_fixture()
  df <- ORFik::ORFik.template.experiment()
  testthat::local_mocked_bindings(
    rc_collection_dir = function(df) fx$collection,
    collection_lib_sizes_file = function(dff) file.path(fx$collection, "QC_STATS", "libSizes_gene_mrna.rds"),
    qc_collection_data = function(df) list(table = data.table::data.table(Run = fx$runs, grade = factor(c("D", rep("A", 11))))),
    global_metrics_load = function(df, qc = NULL) data.table::data.table(Run = fx$runs, frame0 = 60, read_length_mode = 29, unique_pct = 80),
    ortholog_table_source = function(collection_dir = NULL) NULL)
  withr::local_options(RiboCrypt.gene_by_library = fx$out)
  # the shared gene was set by another page's default gene before the card opened: the request wins
  gene <- shiny::reactiveVal(list(id = "ALPHA-G1", label = "ALPHA"))
  request <- shiny::reactiveVal(rc_view_request("gene_card", locus = "BETA"))
  shiny::testServer(gene_card_server, args = list(id = "gene_card", collection = shiny::reactive(df), metadata = fx$metadata,
                                                   gene = gene, request = request), {
    session$flushReact()
    expect_equal(current(), "G2")
    expect_equal(gene()$id, "BETA-G2"); expect_equal(gene()$label, "BETA")   # bar chip: the symbol
    expect_equal(session$returned$current_view()$locus$id, "BETA")
    gene(list(id = "ALPHA-G1", label = "ALPHA")); session$flushReact()       # gene chosen on another page
    expect_equal(current(), "G1")
    request(rc_view_request("gene_card", locus = "G3")); session$flushReact() # a later request
    expect_equal(current(), "G3"); expect_equal(gene()$id, "G3-G3")
    request(rc_view_request("qc")); session$flushReact()                      # requests of other levels are ignored
    expect_equal(current(), "G3")
    # QA2-10: the link keeps the Best libraries panel and its Top N
    expect_null(session$returned$current_view()$tab)
    session$setInputs(view = "libraries", `reco-top_n` = 3)
    v <- session$returned$current_view()
    expect_equal(v$tab, "libraries"); expect_equal(v$settings$top_n, "3")
    url <- app_share_link_url(v, collection = "all_samples-Homo_sapiens")
    expect_match(url, "tab=libraries", fixed = TRUE); expect_match(url, "top_n=3", fixed = TRUE)
    back <- app_share_link_parse(url)$request
    expect_equal(back$tab, "libraries"); expect_equal(rc_view_request_setting(back, "top_n"), "3")
  })
})

test_that("gene card share helpers: panel and Top N (QA2-10)", {
  expect_null(gene_card_share_tab("expression")); expect_null(gene_card_share_tab(NULL))
  expect_equal(gene_card_share_tab("libraries"), "libraries")
  expect_null(gene_card_share_settings("expression", 3))
  expect_null(gene_card_share_settings("libraries", 10))
  expect_null(gene_card_share_settings("libraries", 0))
  expect_equal(gene_card_share_settings("libraries", 3), list(top_n = "3"))
  expect_equal(rc_view_subtab_inputs()[["gene_card"]], "gene_card-view")
})
