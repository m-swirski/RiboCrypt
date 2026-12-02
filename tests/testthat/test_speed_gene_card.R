# Gene tab speed pass (t1202-76): the fast functions give the values of the old ones.

# ---- the functions as they were before the speed pass (references) ----
old_gene_group_stats <- function(studies, min_studies = 3L) {
  out <- studies[, {
    box <- .N >= min_studies
    q <- if (box) stats::quantile(value, c(.25, .75), names = FALSE) else c(NA_real_, NA_real_)
    list(n_studies = .N, n_libraries = sum(n_libraries), median = stats::median(value), q25 = q[1], q75 = q[2],
         min = min(value), max = max(value), box = box)
  }, by = group]
  out[order(-median, -ifelse(is.na(q75), -Inf, q75), -max, group)]
}
old_gene_card_libraries <- function(dt, metadata, grades = NULL, hide_grade_d = TRUE) {
  metadata <- data.table::as.data.table(metadata)
  i <- match(dt$Run, metadata$Run)
  x <- data.table::copy(dt)
  col <- function(name) if (name %in% names(metadata)) as.character(metadata[[name]])[i] else rep(NA_character_, length(i))
  study <- col("BioProject")
  if (all(is.na(study))) study <- col("study_accession")
  x[, `:=`(study = study, group = gene_group_label(metadata)[i], inhibitor = gene_card_inhibitor_label(col("INHIBITOR")),
           libtype = col("LIBRARYTYPE"))]
  x[, grade := if (is.null(grades)) NA_character_ else as.character(grades$grade)[match(Run, grades$Run)]]
  no_meta <- is.na(i) | is.na(x$study) | !nzchar(x$study)
  ribo <- is.na(x$libtype) | x$libtype %in% gene_card_ribo_types()
  keep <- !no_meta & ribo
  is_d <- keep & x$grade %in% "D"
  out <- x[keep & !(hide_grade_d & is_d)]
  out[, libtype := NULL]
  data.table::setattr(out, "n_total", nrow(dt))
  data.table::setattr(out, "n_no_metadata", sum(no_meta))
  data.table::setattr(out, "n_other_type", sum(!no_meta & !ribo))
  data.table::setattr(out, "n_grade_d", sum(is_d))
  out[]
}
old_resolve <- function(x, genes) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x) || is.null(genes) || !nrow(genes)) return(NULL)
  if (x %in% genes$gene_id) return(x)
  hit <- genes$gene_id[endsWith(x, paste0("-", genes$gene_id))]
  if (length(hit)) return(hit[which.max(nchar(hit))])
  hit <- genes$gene_id[toupper(genes$symbol) == toupper(x)]
  if (length(hit)) hit[1] else NULL
}

random_libs <- function(n = 400, seed = 1) {
  set.seed(seed)
  data.table::data.table(Run = sprintf("SRR%06d", seq_len(n)), cds = stats::rpois(n, 20), leaders = stats::rpois(n, 3),
    trailers = stats::rpois(n, 2), lib_size = stats::runif(n, 1e5, 1e7),
    study = sample(sprintf("PRJ%02d", 1:40), n, TRUE), group = sample(c(letters[1:12], "liver | HepG2"), n, TRUE),
    inhibitor = sample(c("chx", "harr", "none stated"), n, TRUE))[, cpm := cds / lib_size * 1e6][]
}

test_that("vectorised medians and group statistics equal stats::median / quantile per group", {
  for (seed in 1:15) {
    libs <- random_libs(seed = seed)
    if (seed %% 3 == 0) libs[sample(.N, 50), cpm := round(cpm)]  # ties
    old_st <- libs[, .(n_libraries = .N, value = stats::median(cpm)), by = .(group, study)]
    st <- gene_card_studies(libs)
    expect_identical(as.data.frame(st), as.data.frame(old_st))
    for (m in c(1L, 3L, 5L)) expect_identical(as.data.frame(gene_group_stats(st, m)), as.data.frame(old_gene_group_stats(old_st, m)))
    old_ps <- libs[, .(value = stats::median(cpm), detected = any(cds >= 25)), by = study]
    expect_identical(as.data.frame(gene_card_per_study(libs, 25)), as.data.frame(old_ps))
    r <- gene_card_studies(libs, "lib_size", group = "inhibitor")
    expect_identical(as.data.frame(r), as.data.frame(libs[, .(n_libraries = .N, value = stats::median(lib_size)), by = .(group = inhibitor, study)]))
  }
  expect_identical(rc_median_by(c(1, 2, NA, 4, 5, 6), c(1L, 1L, 2L, 2L, 3L, 3L), 4L), c(1.5, NA, 5.5, NA))
})

test_that("library table with the memoised per-Run join equals the old join (grades, missing metadata, other types)", {
  fx <- gbl_fixture()
  gene_by_library_build(fx$collection, fx$reference, fx$out, read_table = fx$read_table)
  dt <- gene_by_library_read(fx$collection, "G1", lib_sizes = fx$sizes, option = fx$out)
  meta <- fx$metadata[Run != fx$runs[12]][sample(.N)]
  meta[Run == fx$runs[2], LIBRARYTYPE := "RNA"]
  grades <- data.table::data.table(Run = fx$runs, grade = factor(c("D", rep("A", 10), "D")))
  for (g in list(NULL, grades)) for (hide in c(TRUE, FALSE)) {
    expect_identical(gene_card_libraries(dt, meta, g, hide), old_gene_card_libraries(dt, meta, g, hide))
    expect_identical(gene_card_libraries(dt, meta, g, hide), old_gene_card_libraries(dt, meta, g, hide))  # memo hit
  }
  m2 <- data.table::copy(meta)[, BioProject := NA_character_][, study_accession := "SRPX"]
  expect_identical(gene_card_libraries(dt, m2, grades), old_gene_card_libraries(dt, m2, grades))
})

test_that("gene lookup equals the scans over all genes (id, SYMBOL-id, symbol, longest suffix, unknown)", {
  genes <- data.table::data.table(gene_id = c("G1", "G2", "X-G2", "ENSG1", "G5"), symbol = c("ALPHA", "beta", "BETA", "ENSG1", "ALPHA"))
  for (x in c("G1", "ALPHA-G1", "alpha", "BETA", "a-X-G2", "foo-G2", "ENSG1", "nope", "G", "-", "x-", "ALPHA-G9"))
    expect_identical(gene_by_library_resolve(x, genes), old_resolve(x, genes), info = x)
  expect_null(gene_by_library_resolve("", genes)); expect_null(gene_by_library_resolve(NA_character_, genes))
  expect_null(attr(genes, "rc_lookup"))  # nothing attached to the table
})

test_that("reader with the cached Run list equals a fresh read; a changed product is read again", {
  fx <- gbl_fixture()
  gene_by_library_build(fx$collection, fx$reference, fx$out, read_table = fx$read_table)
  a <- gene_by_library_read(fx$collection, "G1", lib_sizes = fx$sizes, option = fx$out)
  b <- gene_by_library_read(fx$collection, "ALPHA", lib_sizes = fx$sizes, option = fx$out)
  for (x in list(a, b)) data.table::setattr(x, "rc_product", within(attr(x, "rc_product"), seconds <- NULL))
  expect_identical(a, b)
  expect_equal(a$cds, as.numeric(fx$counts$cds["T1a", ]))
  expect_equal(gene_by_library_runs_cached(fx$out, gene_by_library_regions()), fx$runs)
  # a region file with another Run order is refused, as before
  p <- file.path(fx$out, gene_by_library_file("leaders"))
  x <- fst::read_fst(p); fst::write_fst(x[rev(seq_len(nrow(x))), ], p)
  Sys.setFileTime(p, Sys.time() + 5)
  expect_error(gene_by_library_runs_cached(fx$out, gene_by_library_regions()), "Run order differs")
})

test_that("memoised card equals the page's old chain; plots are built once and sent without the builder data", {
  fx <- gbl_fixture()
  gene_by_library_build(fx$collection, fx$reference, fx$out, read_table = fx$read_table)
  df <- ORFik::ORFik.template.experiment()
  grades <- data.table::data.table(Run = fx$runs, grade = factor(c("D", rep("A", 11))))
  testthat::local_mocked_bindings(
    rc_collection_dir = function(df) fx$collection,
    qc_collection_data = function(df) list(table = grades, key = "k1"),
    ortholog_table_source = function(collection_dir = NULL) NULL)
  withr::local_options(RiboCrypt.gene_by_library = fx$out)
  rc_mem_clear("gene_card")
  for (sd in c(FALSE, TRUE)) {
    card <- gene_card_gene_data(df, "G1", fx$metadata, fx$sizes, show_d = sd)
    dt <- gene_by_library_read(fx$collection, "G1", lib_sizes = fx$sizes)
    data.table::setattr(dt, "rc_product", attr(card$counts, "rc_product"))  # same timing attribute
    la <- old_gene_card_libraries(dt, fx$metadata, grades, hide_grade_d = FALSE)
    l <- if (sd) la else la[!grade %in% "D"]
    st <- l[, .(n_libraries = .N, value = stats::median(cpm)), by = .(group, study)]
    expect_identical(as.data.frame(card$libs_all), as.data.frame(la))
    expect_identical(as.data.frame(card$libs), as.data.frame(l))
    expect_identical(as.data.frame(card$studies), as.data.frame(st))
    expect_identical(as.data.frame(card$group_stats), as.data.frame(old_gene_group_stats(st)))
    expect_identical(card$stats, gene_card_stats(l))
    expect_identical(gene_card_ratio_cached(card, "leaders"), gene_card_ratio(l, attr(dt, "gene"), "leaders"))
    expect_identical(gene_card_gene_data(df, "G1", fx$metadata, fx$sizes, show_d = sd), card)  # memo hit
  }
  card <- gene_card_gene_data(df, "G1", fx$metadata, fx$sizes)
  p1 <- gene_card_expression_plot(card, "log", "top", NULL, FALSE, "src")
  expect_identical(gene_card_expression_plot(card, "log", "top", NULL, FALSE, "src"), p1)  # built once
  expect_s3_class(p1, "json")
  expect_true("plotly_click-src" %in% attr(p1, "rc_plotly_events"))
  # the payload renderPlotly() makes for the old figure: same data, layout, config, events
  rows <- rc_strip_rows(card$group_stats, NULL, 30L, TRUE)
  old <- rc_study_strip_plot(card$studies, rows, NULL, scale = "log", x_title = "CPM in the CDS (log scale)",
                             value_label = "CPM", digits = 1L, source = "src")
  inst <- plotly::plotly_build(old)
  ref <- jsonlite::fromJSON(utils::getFromNamespace("toJSON", "htmlwidgets")(htmlwidgets:::createPayload(inst)), simplifyVector = FALSE)
  got <- jsonlite::fromJSON(p1, simplifyVector = FALSE)
  for (k in c("data", "layout", "config", "source", "shinyEvents", "highlight", "base_url")) expect_identical(got$x[[k]], ref$x[[k]], info = k)
  expect_null(got$x$visdat); expect_identical(got$x$attrs, list())  # the builder's copy of the data is not sent
  expect_false(identical(gene_card_expression_plot(card, "linear", "top", NULL, FALSE, "src"), p1))
  expect_s3_class(gene_card_ratio_plot(card, "trailers"), "json")
})

test_that("payload renderer sends the stored value and registers the plot's events in the session", {
  fx <- gbl_fixture()
  gene_by_library_build(fx$collection, fx$reference, fx$out, read_table = fx$read_table)
  p <- rc_plotly_payload(plotly::plot_ly(x = 1:3, y = 1:3, type = "scatter", mode = "markers", source = "s1"))
  shiny::testServer(function(input, output, session) {
    output$plot <- rc_render_plotly_payload(p)
  }, {
    v <- output$plot
    expect_identical(as.character(v), as.character(p))
    expect_true("plotly_click-s1" %in% session$userData$plotlyShinyEventIDs)
  })
})

test_that("prewarmed card: gene written to the shared state only when the tab is shown; outputs render hidden once", {
  fx <- gbl_fixture()
  gene_by_library_build(fx$collection, fx$reference, fx$out, read_table = fx$read_table)
  df <- ORFik::ORFik.template.experiment()
  testthat::local_mocked_bindings(
    rc_collection_dir = function(df) fx$collection,
    collection_lib_sizes_file = function(dff) file.path(fx$collection, "QC_STATS", "libSizes_gene_mrna.rds"),
    qc_collection_data = function(df) list(table = data.table::data.table(Run = fx$runs, grade = "A")),
    global_metrics_load = function(df, qc = NULL) NULL,
    ortholog_table_source = function(collection_dir = NULL) NULL)
  withr::local_options(RiboCrypt.gene_by_library = fx$out)
  gene <- shiny::reactiveVal(NULL)
  shiny::testServer(function(input, output, session) {
    # the module is built while another tab is shown (as by the idle prewarm)
    shiny::observeEvent(input$build, gene_card_server("gene_card", collection = shiny::reactive(df), metadata = fx$metadata, gene = gene,
                                                      browser_options = c(default_gene_meta = "BETA", default_gene = "BETA")))
  }, {
    session$setInputs(navbarID = "Home")
    session$setInputs(build = 1)
    session$flushReact()
    expect_null(gene())                         # the shared gene is untouched
    session$setInputs(navbarID = "gene_card")   # first visit
    expect_equal(gene()$id, "BETA-G2")
  })
  expect_equal(rc_gene_card_prewarm_delay(), 3)
  withr::with_options(list(ribocrypt.gene_card_prewarm = FALSE), expect_null(rc_gene_card_prewarm_delay()))
  expect_true(all(c("expression", "ratio", "title", "tiles") %in% gene_card_page_outputs()))
})

test_that("fast strip payload is the payload of the old plot, byte for byte (boxes, selection, log/linear, phone, ratio)", {
  for (seed in 1:6) {
    libs <- random_libs(n = 500, seed = seed)
    st <- gene_card_studies(libs)
    gs <- gene_group_stats(st)
    sel_runs <- split(libs$Run, rep(c("early", "late"), length.out = nrow(libs)))
    sub <- rc_subset(sel_runs, "Test species", label = "EL")
    sel <- gene_card_selection(libs, sub)
    for (scale in c("log", "linear")) for (ph in c(FALSE, TRUE)) for (s in list(NULL, sel)) for (mode in c("top", "all")) {
      rows <- rc_strip_rows(gs, s, max_rows = if (mode == "top") 30L else 1000L, only_boxes = mode != "all")
      args <- list(st, rows, s, scale = scale, x_title = "CPM", value_label = "CPM", digits = 1L, is_cellphone = ph,
                   source = if (ph) NULL else "src")
      fast <- do.call(rc_study_strip_payload, args)
      slow <- rc_plotly_payload(do.call(rc_study_strip_plot, args))
      expect_identical(as.character(fast), as.character(slow))
      expect_identical(attr(fast, "rc_plotly_events"), attr(slow, "rc_plotly_events"))
    }
    r <- gene_card_ratio(libs, list(utr5_len = 100L, utr3_len = 200L, cds_len = 900L), "leaders", min_cds = 5)
    rows <- rc_strip_rows(r$stats, NULL, max_rows = 8L, only_boxes = sum(r$stats$box) > 0L)
    cl <- stats::setNames(ifelse(gene_card_is_initiation_inhibitor(rows$group), "#d0651f", "#0b8f7c"), rows$group)
    args <- list(r$studies, rows, scale = "linear", x_title = "log2", value_label = "log2 ratio", digits = 2L, row_colours = cl, zero_line = TRUE)
    expect_identical(as.character(do.call(rc_study_strip_payload, args)), as.character(rc_plotly_payload(do.call(rc_study_strip_plot, args))))
  }
  # one row / one point: the old path
  one <- data.table::data.table(group = "a", study = "S1", n_libraries = 1L, value = 5)
  rows <- rc_strip_rows(gene_group_stats(one, 1L), NULL, 30L, FALSE)
  expect_identical(as.character(rc_study_strip_payload(one, rows)), as.character(rc_plotly_payload(rc_study_strip_plot(one, rows))))
  withr::with_options(list(ribocrypt.gene_card_fast_plots = FALSE),
    expect_identical(as.character(rc_study_strip_payload(st, rc_strip_rows(gs, NULL))), as.character(rc_plotly_payload(rc_study_strip_plot(st, rc_strip_rows(gs, NULL))))))
})

test_that("translons of a gene: indexed rows equal the scan, also with empty gene ids in the table", {
  dir <- withr::local_tempdir()
  p <- file.path(dir, "t.fst")
  fst::write_fst(data.frame(ensembl_gene_id = c("G1", "", "g1", "G2", NA, "G1"), ensembl_tx_name = paste0("T", 1:6), type = "uORF", length = 30L,
                            F1 = 1:6, F2 = 0L, F3 = 0L, ORFScores = c(3, 1, 2, 5, 1, 4), ID = paste0("pep", 1:6), coordinates = paste0("1:", 1:6)), p)
  scan <- function(gene_id) { x <- fst::read_fst(p, as.data.table = TRUE); x[toupper(ensembl_gene_id) == toupper(gene_id)]$ID }
  for (g in c("G1", "g1", "G2", "G9")) expect_setequal(gene_card_translons(p, g)$ID, scan(g))
  expect_equal(nrow(gene_card_translons(p, "")), 0L)
})

test_that("prefetch fills the caches the page reads; warm files runs only with a product", {
  fx <- gbl_fixture()
  gene_by_library_build(fx$collection, fx$reference, fx$out, read_table = fx$read_table)
  df <- ORFik::ORFik.template.experiment()
  testthat::local_mocked_bindings(
    rc_collection_dir = function(df) fx$collection,
    qc_collection_data = function(df) list(table = data.table::data.table(Run = fx$runs, grade = "A"), key = "k2"),
    ortholog_table_source = function(collection_dir = NULL) NULL)
  withr::local_options(RiboCrypt.gene_by_library = fx$out)
  rc_mem_clear("gene_card")
  card <- gene_card_prefetch(df, "G2", fx$metadata, fx$sizes, source = "s")
  expect_identical(gene_card_gene_data(df, "G2", fx$metadata, fx$sizes), card)
  expect_true(any(startsWith(ls(card$memo), "plot|expression|log|top")))
  withr::with_options(list(ribocrypt.gene_card_prefetch = FALSE), expect_null(gene_card_prefetch(df, "G3", fx$metadata, fx$sizes)))
  withr::with_options(list(RiboCrypt.gene_by_library = NULL), expect_null(rc_gene_card_warm_files(file.path(fx$root, "none"))))
  withr::with_options(list(ribocrypt.gene_card_warm_files = FALSE), expect_null(rc_gene_card_warm_files(fx$collection)))
})
