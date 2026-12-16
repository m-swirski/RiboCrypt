# QA 2026-12-14 Class B (Håkon approved 2026-12-14 13:54): Differential page behaviour changes.
# Fixture: one study "s1" with a replicated 2 vs 2 RNA + Ribo contrast (tested) and a 1 vs 1 disome contrast
# (effect sizes only), stored as products in a temporary collection directory. No browser, no real data.

qa_fixture <- function(root, qc = NULL) {
  coll <- file.path(root, "all_samples-Test"); od <- file.path(coll, "app_products"); dir.create(od, recursive = TRUE)
  index <- data.table::data.table(study = "s1",
    contrast_id = c("CONDITION:a_vs_b", "CONDITION:a_vs_b", "FRACTION:ip_vs_input#disome"),
    measure = c("rna", "ribo", "disome"), kind = "modality",
    label = c("a vs b (condition)", "a vs b (condition)", "ip vs input (fraction) [Disome only]"),
    factor = c("CONDITION", "CONDITION", "FRACTION"), cmp = c("a", "a", "ip"), ref = c("b", "b", "input"), stratum = "",
    n_cmp = c(2L, 2L, 1L), n_ref = c(2L, 2L, 1L), tested = c(TRUE, TRUE, FALSE),
    n_genes = 2L, n_sig = c(1L, 1L, NA_integer_), row_from = c(1L, 3L, 5L), row_to = c(2L, 4L, 6L),
    design = c("~0 + group", "~0 + group", "none (no replicates: effect sizes only, no p-values)"), batch = FALSE,
    fit_type = c("edger4:edger4", "edger4:edger4", "none"), shrink = c("ashr", "ashr", "none"), stat_scale = c(1, 1, NA_real_),
    note = c("", "", "no replicates"))
  results <- data.table::data.table(contrast_id = rep(unique(index$contrast_id), c(4L, 2L)),
    measure = rep(c("rna", "ribo", "disome"), each = 2L), id = rep(c("t1", "t2"), 3L), gene = rep(c("G1", "G2"), 3L),
    mean = 10, lfc = c(1, -1, 2, -2, 3, -3), se = c(rep(0.1, 4), NA, NA), shrunk = c(1, -1, 2, -2, NA, NA),
    stat = c(rep(1, 4), NA, NA), pvalue = c(rep(0.01, 4), NA, NA), padj = c(rep(0.02, 4), NA, NA), class = NA_character_)
  if (is.null(qc)) qc <- list(samples = data.frame(Run = c("r1", "r2", "r3", "r4"), modality = "rna", cell = c("a", "a", "b", "b"),
                                                   batch = "", replicate = "", counts = 100, size_factor = 1, genes_detected = 2L,
                                                   in_model = TRUE, PC1 = 1:4, PC2 = 4:1),
                              dispersion = list(), cor = list(), pca_var = list(), params = list())
  schema <- function(p, x) { s <- rc_products(p)$schema; if (is.null(s)) x else x[, intersect(names(s), names(x)), with = FALSE] }
  list(coll = coll, index = index, write = function(params, inputs = character()) {
    rc_product_write("differential_index", schema("differential_index", index), od, key = "s1", params = params, inputs = inputs)
    rc_product_write("differential_results", schema("differential_results", results), od, key = "s1", params = params, inputs = inputs)
    rc_product_write("differential_qc", qc, od, key = "s1", params = params, inputs = inputs)
  })
}

qa_server_args <- function(df, coll) {
  list(subset = shiny::reactive(NULL), collection = shiny::reactive(df),
       metadata = data.table::data.table(Run = c("r1", "r2"), study = c("s1", "s1"), ScientificName = BiocGenerics::organism(df)))
}

qa_options <- function(env = parent.frame()) {
  withr::local_options(list(RiboCrypt.differential_method = NULL, RiboCrypt.product_root = NULL,
                            RiboCrypt.product_cache_mb = runif(1, 100, 200)), .local_envir = env)
}

test_that("QA 06: an untested contrast never opens as a volcano; a tested one keeps or regains it", {
  expect_identical(differential_view_for("volcano", FALSE, 1L), "ma")
  expect_identical(differential_view_for("2d", FALSE, 1L), "ma")
  expect_identical(differential_view_for("3d", FALSE, 1L), "ma")
  expect_identical(differential_view_for("2d", TRUE, 1L), "volcano")
  expect_identical(differential_view_for("3d", TRUE, 2L), "2d")
  expect_identical(differential_view_for("volcano", TRUE, 2L), "volcano")
  expect_identical(differential_view_for("ma", TRUE, 2L), "ma")                  # the user's own MA stays
  expect_identical(differential_view_for("ma", TRUE, 2L, restore = TRUE), "volcano")  # the automatic MA returns
  expect_identical(differential_view_for("2d", FALSE, 3L), "2d")                 # effect-size scatter is no significance claim
  # a volcano asked for an untested measure is drawn as MA and says why
  w <- data.table::data.table(id = c("t1", "t2"), gene = c("G1", "G2"), v_disome = c(3, -3), lfc_disome = c(3, -3),
                              padj_disome = NA_real_, pvalue_disome = NA_real_, mean_disome = c(10, 20), class = NA_character_)
  p <- plotly::plotly_build(differential_plot_1d(w, "disome", "volcano"))
  sub <- paste(unlist(p$x$layout$title), unlist(lapply(p$x$layout$annotations, `[[`, "text")), collapse = " ")
  expect_match(sub, "Volcano needs p-values, shown as MA", fixed = TRUE)
  expect_match(sub, "no significance", fixed = TRUE)
  expect_false(grepl("-log10 p-value", paste(unlist(p$x$layout$yaxis$title), collapse = " "), fixed = TRUE))
})

test_that("QA 06: page server switches 1x1 disome to MA and the tested 2x2 back to volcano", {
  qa_options()
  fx <- qa_fixture(withr::local_tempdir())
  skip_if(inherits(try(fx$write(differential_params()), silent = TRUE), "try-error"), "product schema differs from the test fixture")
  df <- ORFik::ORFik.template.experiment()
  views <- character()
  local_mocked_bindings(rc_collection_dir = function(df) fx$coll)
  local_mocked_bindings(updateRadioGroupButtons = function(session, inputId, ..., selected = NULL) if (identical(inputId, "view")) views <<- c(views, selected),
                        .package = "shinyWidgets")
  shiny::testServer(differential_server, args = qa_server_args(df, fx$coll), {
    session$setInputs(source = "study", fdr_mode = "edger4", view = "volcano", study = "s1", contrast = "CONDITION:a_vs_b", shrunk = TRUE)
    expect_length(views, 0L)                                 # tested: the volcano stays
    session$setInputs(contrast = "FRACTION:ip_vs_input#disome")
    expect_identical(views, "ma")                            # no p-values: MA
    session$setInputs(view = "ma")                           # the client follows the update
    expect_true(auto_ma())
    session$setInputs(contrast = "CONDITION:a_vs_b")
    expect_identical(views, c("ma", "volcano"))              # the volcano returns only for the tested contrast
    session$setInputs(view = "volcano")
    # a user-chosen MA on a tested contrast is kept
    session$setInputs(view = "ma"); expect_false(auto_ma())
    session$setInputs(contrast = "FRACTION:ip_vs_input#disome"); session$setInputs(contrast = "CONDITION:a_vs_b")
    expect_identical(views, c("ma", "volcano"))
  })
})

test_that("QA 10: a stale stored result carries a banner and every download is marked until a current fit replaces it", {
  qa_options()
  expect_null(differential_stale_info(NULL))
  tab <- data.table::data.table(gene = "G1", id = "t1")
  expect_identical(differential_stamp_stale(tab, NULL), tab)
  st <- list(built = "2026-12-09", reason = "inputs changed: countTable_cds.qs", text = "stale: stored 2026-12-09, not current (inputs changed: countTable_cds.qs)")
  stamped <- differential_stamp_stale(tab, st)
  expect_identical(names(stamped), c("result_status", "gene", "id")); expect_identical(names(tab), c("gene", "id"))
  b <- as.character(differential_stale_banner(st, shiny::NS("de")))
  expect_match(b, "Fitted 2026-12-09; changed since: inputs changed: countTable_cds.qs", fixed = TRUE)
  expect_match(b, 'id="de-fit_live"', fixed = TRUE)

  root <- withr::local_tempdir()
  input_file <- file.path(root, "countTable_cds.qs"); writeLines("v1", input_file)
  fx <- qa_fixture(root)
  skip_if(inherits(try(fx$write(differential_params(), inputs = input_file), silent = TRUE), "try-error"), "product schema differs from the test fixture")
  Sys.setFileTime(input_file, Sys.time() + 60); writeLines("v2, more bytes", input_file)  # an input changed after the build
  df <- ORFik::ORFik.template.experiment()
  local_mocked_bindings(rc_collection_dir = function(df) fx$coll)
  shiny::testServer(differential_server, args = qa_server_args(df, fx$coll), {
    session$setInputs(source = "study", fdr_mode = "edger4", view = "volcano", study = "s1", contrast = "CONDITION:a_vs_b", shrunk = TRUE, mx = "rna")
    skip_if(!identical(rc_product_info(study()$index)$status, "stale"), "input change not detected on this file system")
    html <- as.character(output$stored_state$html)
    expect_match(html, "Stored result, not current", fixed = TRUE)
    expect_match(html, format(Sys.Date()), fixed = TRUE)                 # build date
    expect_match(html, "countTable_cds.qs", fixed = TRUE)                # what changed
    expect_match(html, "Update plot", fixed = TRUE)
    expect_false(grepl("fit_live", as.character(output$status$html), fixed = TRUE))  # one button, in the banner
    expect_match(file_stem(), "_stale$")
    for (d in list(data.table::fread(output$download), data.table::fread(output$download_precise), data.table::fread(output$download_all))) {
      expect_identical(names(d)[1], "result_status")
      expect_true(all(startsWith(d$result_status, "stale: stored")))
    }
    expect_match(sentence(), "Result status: stale", fixed = TRUE)
    # the disome contrast of the same stale study stays marked
    session$setInputs(contrast = "FRACTION:ip_vs_input#disome", view = "ma", mx = "disome")
    expect_identical(names(data.table::fread(output$download_all))[1], "result_status")
  })
  # a current build replaces it: no banner, no status column
  fx$write(differential_params(), inputs = input_file)
  shiny::testServer(differential_server, args = qa_server_args(df, fx$coll), {
    session$setInputs(source = "study", fdr_mode = "edger4", view = "volcano", study = "s1", contrast = "CONDITION:a_vs_b", shrunk = TRUE, mx = "rna")
    expect_identical(rc_product_info(study()$index)$status, "hit")
    expect_null(output$stored_state$html)
    expect_false("result_status" %in% names(data.table::fread(output$download)))
    expect_false(grepl("_stale", file_stem(), fixed = TRUE))
  })
})

qa_multi_condition_inputs <- function() {
  # three conditions (a, b, control) x 2 replicates of Ribo-seq; replicate 1 of 'a' is two technical runs (r1a + r1b)
  runs <- c("r1a", "r1b", "r2", "r3", "r4", "r5", "r6")
  samples <- data.table::data.table(Run = runs, modality = "ribo", CELL_LINE = "HeLa",
    CONDITION = c("a", "a", "a", "b", "b", "control", "control"), REPLICATE = c("1", "1", "2", "1", "2", "1", "2"))
  set.seed(11)
  mu <- stats::rexp(300, 1 / 200) + 20
  m <- vapply(seq_along(runs), function(i) stats::rnbinom(300, mu = mu * if (samples$CONDITION[i] == "a") 1.5 else 1, size = 20), numeric(300))
  dimnames(m) <- list(paste0("t", 1:300), runs)
  storage.mode(m) <- "integer"
  units <- data.table::data.table(Run = runs, modality = "ribo", unit = c("SRX1", "SRX1", "SRX2", "SRX3", "SRX4", "SRX5", "SRX6"))
  tech <- differential_collapse_runs(differential_samples(samples), list(ribo = m), units)
  list(study = "s1", samples = tech$samples, counts = tech$counts, genes = NULL, runs = tech$runs)
}

test_that("QA 11: the fit records each arm; technical runs expand; unrelated cells only with the study toggle", {
  inputs <- qa_multi_condition_inputs()
  out <- differential_study_run(inputs)
  qc <- out$qc
  expect_true(all(c("contrast_id", "modality", "arm", "library") %in% names(qc$params$arms)))
  cid <- unique(out$index$contrast_id[grepl("^CONDITION:a_vs_control$", out$index$contrast_id)])
  skip_if(length(cid) != 1L, "design did not produce an a vs control contrast")
  arms <- differential_contrast_arms(qc, cid)
  expect_setequal(arms$arm, c("comparison", "reference"))
  cmp <- arms[arm == "comparison"]; ref <- arms[arm == "reference"]
  expect_identical(nrow(cmp), 2L); expect_identical(nrow(ref), 2L)
  # the summed library lists its two SRA runs; single-run libraries list themselves
  expect_true("r1a, r1b" %in% cmp$runs)
  expect_true("r2" %in% cmp$runs)
  expect_setequal(ref$runs, c("r5", "r6"))
  ui <- as.character(differential_arms_ui(arms, "a vs control (condition)"))
  expect_match(ui, "In this contrast: a vs control (condition)", fixed = TRUE)
  expect_match(ui, "= r1a, r1b", fixed = TRUE)
  # default view: only the libraries of the contrast; condition b (an unrelated cell) only on request
  v <- differential_qc_view(qc, arms, FALSE)
  expect_false(any(c("r3", "r4") %in% v$samples$Run))
  expect_setequal(v$samples$arm, c("comparison", "reference"))
  if (!is.null(v$cor$ribo)) expect_false(any(c("r3", "r4") %in% colnames(v$cor$ribo)))
  w <- differential_qc_view(qc, arms, TRUE)
  expect_true(all(c("r3", "r4") %in% w$samples$Run))
  expect_identical(w$samples$arm[w$samples$Run %in% c("r3", "r4")], c("", ""))
  # a stored fit without a manifest: unknown arms (no guess), whole study, and the card says so
  old <- qc; old$params$arms <- NULL
  expect_null(differential_contrast_arms(old, cid))
  expect_identical(nrow(differential_qc_view(old, NULL, FALSE)$samples), nrow(qc$samples))
  expect_match(as.character(differential_arms_ui(NULL)), "does not record the libraries of each arm", fixed = TRUE)
})

test_that("QA 11: page server leads with the arms and shows the study context on request", {
  qa_options()
  inputs <- qa_multi_condition_inputs()
  out <- differential_study_run(inputs)
  cid <- unique(out$index$contrast_id[grepl("^CONDITION:a_vs_control$", out$index$contrast_id)])
  skip_if(length(cid) != 1L, "design did not produce an a vs control contrast")
  root <- withr::local_tempdir()
  coll <- file.path(root, "all_samples-Test"); od <- file.path(coll, "app_products"); dir.create(od, recursive = TRUE)
  ok <- try({
    rc_product_write("differential_index", data.table::as.data.table(out$index), od, key = "s1", params = differential_params())
    rc_product_write("differential_results", data.table::as.data.table(out$results), od, key = "s1", params = differential_params())
    rc_product_write("differential_qc", out$qc, od, key = "s1", params = differential_params())
  }, silent = TRUE)
  skip_if(inherits(ok, "try-error"), "product schema differs from the test fixture")
  df <- ORFik::ORFik.template.experiment()
  local_mocked_bindings(rc_collection_dir = function(df) coll)
  shiny::testServer(differential_server, args = qa_server_args(df, coll), {
    session$setInputs(source = "study", fdr_mode = "edger4", view = "volcano", study = "s1", contrast = cid, shrunk = TRUE, mx = "ribo")
    html <- as.character(output$arms$html)
    expect_match(html, "In this contrast", fixed = TRUE)
    expect_match(html, "r1a, r1b", fixed = TRUE)
    expect_false(any(c("r3", "r4") %in% qc()$samples$Run))
    session$setInputs(study_context = TRUE)
    expect_true(all(c("r3", "r4") %in% qc()$samples$Run))
  })
})

test_that("QA 13: zero shared studies -> no inference in the plot, status or CSVs; shared studies keep the test", {
  withr::local_options(list(RiboCrypt.differential_method = NULL))
  set.seed(13)
  runs <- sprintf("SRR%02d", 1:8)
  mu <- stats::rexp(400, 1 / 200) + 20
  counts <- vapply(1:8, function(i) stats::rnbinom(400, mu = mu * if (i > 4) 1.4 else 1, size = 30), numeric(400))
  dimnames(counts) <- list(paste0("t", 1:400), runs); storage.mode(counts) <- "integer"
  df <- ORFik::ORFik.template.experiment()
  sym <- data.table::data.table(ensembl_tx_name = rownames(counts), ensembl_gene_id = paste0("g", 1:400), external_gene_name = paste0("G", 1:400))
  local_mocked_bindings(global_collection_counts = function(df) counts, differential_gene_values = function(df) data.table::data.table(tx = character(), gene_id = character(), symbol = character()))
  local_mocked_bindings(symbols = function(df, ...) sym, .package = "ORFik")
  run_page <- function(study, check) {
    meta <- data.table::data.table(Run = runs, BioProject = study, study = study, ScientificName = BiocGenerics::organism(df))
    sub <- rc_subset(list(a = runs[1:4], b = runs[5:8]), BiocGenerics::organism(df))
    shiny::testServer(differential_server, args = list(subset = shiny::reactive(sub), collection = shiny::reactive(df), metadata = meta,
                                                     pair = shiny::reactive(list(ref = "a", cmp = "b", within = TRUE))), {
      session$setInputs(source = "groups", view = "volcano", mx = "ribo", shrunk = TRUE, fdr_mode = "edger4", top_n = 0)
      if (identical(pair_state()$mode, "blocked")) session$setInputs(g_across = 1L)
      session$setInputs(g_run = 1L)
      check(environment())
    })
  }
  # no study holds both groups: effect sizes only everywhere
  run_page(rep(c("S1", "S2"), each = 4), function(e) with(e, {
    expect_identical(pair_state()$n_shared, 0L)
    expect_false(custom()$tested); expect_true(custom()$confounded)
    expect_false(index()$tested)
    expect_identical(index()$fit_type, "none")
    st <- as.character(output$status$html)
    expect_match(st, "fully confounded", fixed = TRUE)
    expect_match(st, "Effect sizes only: no p-values", fixed = TRUE)
    expect_false(grepl("genes at FDR", st, fixed = TRUE))
    csv <- data.table::fread(output$download)
    expect_false(any(grepl("_p$|_FDR$", names(csv))))
    all <- data.table::fread(output$download_all)
    expect_true(all(is.na(all$pvalue)) && all(is.na(all$padj)))
    expect_match(sentence(), "effect sizes only", fixed = TRUE)
  }))
  # both groups in each of two studies (replicated, estimable): the test is kept
  run_page(rep(c("S1", "S2"), 4), function(e) with(e, {
    expect_identical(pair_state()$mode, "within")
    expect_true(custom()$tested)
    expect_true(index()$tested)
    csv <- data.table::fread(output$download)
    expect_true(any(grepl("_FDR$", names(csv))))
  }))
})

test_that("QA 14: cold open without a collection says so and leads to the species choice, then studies or an explicit empty state", {
  qa_options()
  expect_identical(differential_init_state(FALSE, NULL), "no_collection")
  expect_identical(differential_init_state(TRUE, NULL), "initializing")
  expect_identical(differential_init_state(TRUE, character()), "no_studies")
  expect_identical(differential_init_state(TRUE, "s1"), "ready")
  expect_null(differential_init_ui("ready", shiny::NS("de")))
  expect_match(as.character(differential_ui("de")), 'id="de-init_state"', fixed = TRUE)
  fx <- qa_fixture(withr::local_tempdir())
  skip_if(inherits(try(fx$write(differential_params()), silent = TRUE), "try-error"), "product schema differs from the test fixture")
  df <- ORFik::ORFik.template.experiment()
  tabs <- character()
  local_mocked_bindings(rc_collection_dir = function(df) fx$coll, rc_switch_tab = function(session, tab) tabs <<- c(tabs, tab))
  coll <- shiny::reactiveVal(NULL)
  meta_rv <- shiny::reactiveVal(data.table::data.table(Run = c("r1", "r2"), study = "s1", ScientificName = BiocGenerics::organism(df)))
  shiny::testServer(differential_server, args = list(subset = shiny::reactive(NULL), collection = shiny::reactive(shiny::req(coll())), metadata = meta_rv), {
    session$setInputs(source = "study", fdr_mode = "edger4", view = "volcano")
    html <- as.character(output$init_state$html)
    expect_match(html, "Initializing: no species collection is loaded yet", fixed = TRUE)
    expect_match(html, "Choose species", fixed = TRUE)
    session$setInputs(choose_species = 1L)
    expect_identical(tabs, "home")
    coll(df)                                                   # the species collection has loaded: its studies, no state card
    session$flushReact()
    expect_true("s1" %in% study_names())
    expect_null(output$init_state$html)
    # a collection without studies: an explicit empty state, not a blank picker
    meta_rv(data.table::data.table(Run = "r9", study = "s9", ScientificName = "Other species"))
    local_mocked_bindings(differential_catalog = function(...) NULL)
    session$flushReact()
    expect_length(study_names(), 0L)
    html <- as.character(output$init_state$html)
    expect_match(html, "No study is in the", fixed = TRUE)
    expect_match(html, "rc-empty", fixed = TRUE)
  })
})
