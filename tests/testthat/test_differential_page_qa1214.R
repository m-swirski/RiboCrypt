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
