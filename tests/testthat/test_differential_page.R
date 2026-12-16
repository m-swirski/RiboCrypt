# Differential tab: static UI contract (workflow spec T13, naming contract) and summary helpers
test_that("the Differential tab holds the study-contrast module and no Welch gene button", {
  html <- as.character(global_ui("global"))
  expect_match(html, 'data-value="Library metrics"', fixed = TRUE)
  expect_match(html, 'data-value="Differential"', fixed = TRUE)
  expect_match(html, 'id="global-de-plot"', fixed = TRUE)
  expect_match(html, 'id="global-groups_ui"', fixed = TRUE)
  expect_false(grepl("global-run_genes", html, fixed = TRUE))
  expect_false(grepl("Welch", html, fixed = TRUE))
  # naming contract: Update plot, Selection groups, Download
  expect_match(html, "Update plot", fixed = TRUE)
  expect_match(html, "Selection groups", fixed = TRUE)
  expect_false(grepl("Subset groups", html, fixed = TRUE))
  # views and the options drawer
  for (v in c("volcano", "ma", "2d", "3d")) expect_match(html, sprintf('value="%s"', v), fixed = TRUE)
  expect_match(html, "rc-page-settings", fixed = TRUE)
  expect_match(html, "Samples and model", fixed = TRUE)
})

test_that("the old Differential expression entry redirects to the Global page", {
  expect_identical(rc_legacy_tab("Differential expression"), "global")
  expect_identical(rc_legacy_tab("DEG"), "global")
})

test_that("summary line states arms, tests and missing replicates, per backend", {
  rows <- data.table::data.table(measure = c("rna", "te", "disome"), kind = c("modality", "ratio", "modality"), n_cmp = c(3L, 3L, 1L), n_ref = c(3L, 2L, 2L),
                                 tested = c(TRUE, TRUE, FALSE), n_genes = c(12000L, 9000L, 8000L), n_sig = c(250L, 40L, NA), design = "~0 + group",
                                 batch = FALSE, fit_type = "edger4:edger4", stat_scale = c(1.02, 1.9, NA), note = c("", "", "no replicates"))
  txt <- as.character(shiny::tagList(differential_summary_tags(rows)))
  expect_match(txt, "3 vs 3 libraries", fixed = TRUE)
  expect_match(txt, "250 of 12,000 genes at FDR 5%", fixed = TRUE)
  expect_match(txt, "no replicates: effect sizes only, no p-values", fixed = TRUE)
  expect_match(txt, "Test statistic scale of TE is 1.90", fixed = TRUE)
  expect_match(txt, "Model: edgeR QL, quasi-likelihood F test; design ~0 + group", fixed = TRUE)
  expect_match(txt, "interaction tests", fixed = TRUE)
  expect_false(grepl("Wald", txt, fixed = TRUE))
  # default backend with few replicates: the caution is about power, not about the FDR (DE_METHOD.md)
  expect_match(txt, "2 replicates in the smaller group: the FDR of this test held in simulations", fixed = TRUE)
  expect_match(txt, "ratio (TE) changes", fixed = TRUE)
  expect_false(grepl("optimistic", txt, fixed = TRUE))
  note <- differential_small_n_note(rows[measure == "rna"])
  expect_identical(note$attribs$`data-kind`, "power")
  expect_match(as.character(note), "3 replicates in the smaller group", fixed = TRUE)
  expect_null(differential_small_n_note(data.table::copy(rows)[, `:=`(n_cmp = 5L, n_ref = 6L)]))
  # the DESeq2 backend keeps its own caution (optimistic Wald test), also in the summary line
  d2 <- data.table::copy(rows)[, fit_type := "deseq2:parametric"]
  txt2 <- as.character(shiny::tagList(differential_summary_tags(d2)))
  expect_match(txt2, "Model: DESeq2 Wald, Wald test; design ~0 + group", fixed = TRUE)
  expect_match(txt2, "Fewer than 4 replicates per group: the DESeq2 interaction (ratio) test is optimistic", fixed = TRUE)
  expect_identical(differential_small_n_note(d2[measure == "rna"])$attribs$`data-kind`, "fdr")
  expect_match(as.character(differential_small_n_note(d2[measure == "rna"])), "the DESeq2 Wald test is optimistic", fixed = TRUE)
  # a contrast without a model names no backend
  expect_match(as.character(shiny::tagList(differential_summary_tags(data.table::copy(rows[measure == "disome"])[, `:=`(fit_type = "none", design = "none (no replicates: effect sizes only, no p-values)")]))),
               "No model (no replicates", fixed = TRUE)
})

test_that("the Method tab describes the active backend", {
  ed <- as.character(differential_method_text("edger4"))
  expect_match(ed, "quasi-likelihood F test", fixed = TRUE)
  expect_match(ed, "glmQLFit(robust = TRUE, legacy = FALSE)", fixed = TRUE)
  expect_match(ed, "Benjamini-Hochberg FDR over the genes passing the count filter", fixed = TRUE)
  expect_match(ed, "prior count of 0.125", fixed = TRUE)
  expect_match(ed, "batch", fixed = TRUE)
  expect_match(ed, "~ 0 + assay:group", fixed = TRUE)
  expect_match(ed, "never shrunken", fixed = TRUE)
  expect_false(grepl("independent filtering|local dispersion trend", ed))
  de <- as.character(differential_method_text("deseq2"))
  expect_match(de, "Wald test", fixed = TRUE)
  expect_match(de, "independent filtering", fixed = TRUE)
  expect_match(de, "optimistic", fixed = TRUE)
  # no claim beyond the evidence: the permutation result is stated with its exceptions, and the replicate caveat is there
  expect_match(ed, "5 and 853 genes", fixed = TRUE)
  expect_match(ed, "replicates that are not comparable", fixed = TRUE)
  expect_false(grepl(" [,.;)]", gsub("<[^>]+>", "", ed)))   # no space before punctuation
  # the page shows the default's text
  expect_match(as.character(differential_ui("de")), "edgeR (version 4) quasi-likelihood", fixed = TRUE)
  for (m in differential_methods()) expect_true(all(nzchar(unlist(differential_method_info(m)))))
})

test_that("selection groups that share no study: explained, across-study model offered with its caveat", {
  tab <- data.table::data.table(Run = sprintf("R%d", 1:8), group = rep(c("a", "b"), each = 4), study = rep(c("S1", "S2"), each = 4))
  st <- differential_pair_state(tab, "a", "b", within = TRUE)
  expect_identical(st$mode, "blocked")
  expect_identical(c(st$n_shared, st$n_within, st$n_ref, st$n_cmp), c(0L, 0L, 4L, 4L))
  ui <- as.character(differential_pair_state_ui(st, shiny::NS("x")))
  expect_match(ui, "No study holds both groups", fixed = TRUE)
  expect_match(ui, 'id="x-g_across"', fixed = TRUE)
  expect_match(ui, "Compare across studies (effect sizes only)", fixed = TRUE)
  expect_match(ui, "confounded", fixed = TRUE)
  expect_match(ui, "not independent replicates", fixed = TRUE)
  ac <- differential_pair_state(tab, "a", "b", within = TRUE, across = TRUE)
  expect_identical(ac$mode, "across"); expect_true(ac$forced)
  expect_match(as.character(differential_pair_state_ui(ac, shiny::NS("x"))), "Back to the within-study model", fixed = TRUE)
  # groups inside shared studies: the within-study model, no offer
  tab2 <- data.table::copy(tab)[, study := rep(c("S1", "S2"), 4)]
  w <- differential_pair_state(tab2, "a", "b", within = TRUE)
  expect_identical(c(w$mode, w$n_shared, w$n_within), c("within", "2", "8"))
  expect_false(grepl("g_across", as.character(differential_pair_state_ui(w, shiny::NS("x"))), fixed = TRUE))
  expect_identical(differential_pair_state(tab2, "a", "b", within = FALSE)$mode, "across")
  expect_identical(differential_custom_note(list(confounded = TRUE, tested = TRUE, note = "study could not be used"), ac),
                   "across studies, ~ group: group and study confounded, p-values not reliable")
  expect_identical(differential_custom_note(list(confounded = TRUE, tested = FALSE, note = "group and study fully confounded: effect sizes only"), ac),
                   "across studies: group and study fully confounded, effect sizes only (no p-values)")
})

test_that("a clicked gene is written in the gene-box value format of the context bar", {
  values <- data.table::data.table(tx = c("ENST1", "ENST2", "ENST3"), gene_id = c("ENSG00000128272", "ENSG00000000002", NA),
                                   symbol = c("ATF4", NA, "X"))
  v <- differential_gene_value("ENST1", "ATF4", values)
  expect_identical(v, "ATF4-ENSG00000128272")
  expect_identical(rc_context_gene_label(v), "ATF4")
  expect_identical(differential_gene_value("ENST2", "ENSG00000000002", values), "ENSG00000000002")  # no symbol: bare gene id
  expect_identical(differential_gene_value("ENST3", "X", values), "ENST3")                            # no gene id: transcript
  expect_identical(differential_gene_value("ENST9", "Y", values), "ENST9")
  expect_identical(differential_gene_value("ENST1", "ATF4", values[0]), "ENST1")
})

test_that("the Differential views carry the Download menu and the fairness badge slot", {
  html <- as.character(differential_ui("global-de"))
  expect_match(html, 'id="global-de-export-csv"', fixed = TRUE)
  expect_match(html, 'id="global-de-export_qc-csv"', fixed = TRUE)
  expect_match(html, 'id="global-de-disp_note"', fixed = TRUE)
})

test_that("badge of a live custom contrast and of a precomputed table", {
  live <- as.character(rc_product_badge(list(id = "differential_custom", source = "live", status = "custom", reason = "custom contrast",
                                             built_at = NA, path = NA, seconds = NA_real_)))
  expect_match(live, "computed live: custom contrast", fixed = TRUE)
  pre <- as.character(rc_product_badge(list(id = "differential_index", key = "s", source = "precomputed", status = "hit", reason = "",
                                            built_at = "2026-12-01 23:59:00 UTC", path = "x", seconds = 0.01)))
  expect_match(pre, "precomputed 2026-12-01", fixed = TRUE)
})

test_that("study select update always carries a value (no client error when there are no studies)", {
  expect_identical(differential_selected_one(NULL, character()), "")
  expect_identical(differential_selected_one("x", character()), "")
  expect_identical(differential_selected_one(NULL, c(`Study A` = "a", `Study B` = "b")), "a")
  expect_identical(differential_selected_one("b", c(`Study A` = "a", `Study B` = "b")), "b")
  expect_identical(differential_selected_one("zz", list(Group = c("a", "b"))), "a")
})

test_that("default study: the first choice with a stored contrast, never decided by a fit (Håkon 2026-12-08)", {
  ch <- c(`A | not precomputed (live)` = "a", `B | RNA + Ribo | 3 contrasts` = "b", `C | RNA | 1 contrast` = "c")
  asked <- character()
  stored <- function(s) { asked <<- c(asked, s); s %in% c("b", "c") }
  expect_identical(differential_default_study(ch, stored), "b")
  expect_identical(asked, c("a", "b"))  # stops at the first stored study
  expect_identical(differential_default_study(ch, function(s) FALSE), "a")  # none stored: first choice, page shows the empty state
  expect_identical(differential_default_study(ch, function(s) stop("unreadable")), "a")
  expect_identical(differential_default_study(character(), function(s) TRUE), "")
  n <- 0L
  expect_identical(differential_default_study(stats::setNames(letters, LETTERS), function(s) { n <<- n + 1L; FALSE }, max_check = 5L), "a")
  expect_identical(n, 5L)
})

# One study ("s1") with stored index + results products in <root>/all_samples-Test/app_products
stored_fixture <- function(root) {
  coll <- file.path(root, "all_samples-Test"); od <- file.path(coll, "app_products"); dir.create(od, recursive = TRUE)
  index <- data.table::data.table(study = "s1", contrast_id = "CONDITION:a_vs_b", measure = c("rna", "ribo"), kind = "modality",
    label = "a vs b (condition)", factor = "CONDITION", cmp = "a", ref = "b", stratum = "", n_cmp = 2L, n_ref = 2L, tested = TRUE,
    n_genes = 2L, n_sig = 1L, row_from = c(1L, 3L), row_to = c(2L, 4L), design = "~0 + group", batch = FALSE,
    fit_type = "edger4:edger4", shrink = "ashr", stat_scale = 1, note = "")
  results <- data.table::data.table(contrast_id = "CONDITION:a_vs_b", measure = rep(c("rna", "ribo"), each = 2L), id = rep(c("t1", "t2"), 2L),
    gene = rep(c("G1", "G2"), 2L), mean = 10, lfc = c(1, -1, 2, -2), se = 0.1, shrunk = c(1, -1, 2, -2), stat = 1, pvalue = 0.01, padj = 0.02,
    class = NA_character_)
  schema <- function(p, x) { s <- rc_products(p)$schema; if (is.null(s)) x else x[, intersect(names(s), names(x)), with = FALSE] }
  list(coll = coll, index = index, write = function(params) {
    rc_product_write("differential_index", schema("differential_index", index), od, key = "s1", params = params)
    rc_product_write("differential_results", schema("differential_results", results), od, key = "s1", params = params)
  })
}

test_that("stored-only read: stale products are shown, a missing study raises 'not stored', nothing is fitted", {
  withr::local_options(list(RiboCrypt.differential_method = NULL, RiboCrypt.product_root = NULL, RiboCrypt.product_cache_mb = runif(1, 100, 200)))
  fx <- stored_fixture(withr::local_tempdir()); coll <- fx$coll; write <- fx$write
  old <- differential_params(); old$design <- "older rules"
  skip_if(inherits(try(write(old), silent = TRUE), "try-error"), "product schema differs from the test fixture")
  # products built with other parameters: stale for the app, but stored -> shown without a fit
  expect_identical(rc_product_status("differential_index", coll, "s1", params = differential_params())$status, "stale")
  expect_true(differential_study_stored(coll, "s1"))
  expect_false(differential_study_stored(coll, "s2"))
  local_mocked_bindings(differential_study_inputs = function(...) stop("a live fit was started"),
                        differential_study_run = function(...) stop("a live fit was started"))
  st <- differential_study_get(coll, "s1", live = FALSE)
  info <- rc_product_info(st$index)
  expect_identical(c(info$source, info$status), c("precomputed", "stale"))
  expect_match(rc_product_label(info), "^stored .*not current \\(parameters changed\\)")
  r <- st$results("CONDITION:a_vs_b", "ribo")
  expect_identical(r$id, c("t1", "t2")); expect_equal(r$lfc, c(2, -2))
  # a study without stored products: classed condition, still no fit
  e <- tryCatch(differential_study_get(coll, "s2", live = FALSE), rc_differential_not_stored = function(e) e)
  expect_s3_class(e, "rc_differential_not_stored")
  expect_match(conditionMessage(e), "No stored contrast for s2 (not precomputed).", fixed = TRUE)
  # only live = TRUE (the "Update plot" button) reaches the fit
  expect_error(differential_study_get(coll, "s2", live = TRUE), "a live fit was started")
  expect_error(differential_study_get(coll, "s1", live = TRUE), "a live fit was started")  # stale + live asked = refit
  # current products are a plain hit either way
  write(differential_params())
  expect_identical(rc_product_info(differential_study_get(coll, "s1", live = FALSE)$index)$status, "hit")
  expect_identical(rc_product_info(differential_study_get(coll, "s1")$index)$source, "precomputed")
})

test_that("the page fits live only behind the 'Update plot' button", {
  src <- paste(deparse(body(differential_server)), collapse = "\n")
  expect_match(src, "observeEvent(input$fit_live", fixed = TRUE)
  expect_match(src, "live = live", fixed = TRUE)
  expect_length(gregexpr("differential_study_get(", src, fixed = TRUE)[[1]], 1L)  # one call site, gated by live_ok
  ui <- as.character(differential_ui("de"))
  expect_match(ui, 'id="de-stored_state"', fixed = TRUE)
})

test_that("page server: stored contrast on open, 'not stored' state with the button, fit only after the click", {
  withr::local_options(list(RiboCrypt.differential_method = NULL, RiboCrypt.product_root = NULL, RiboCrypt.product_cache_mb = runif(1, 100, 200)))
  fx <- stored_fixture(withr::local_tempdir())
  old <- differential_params(); old$design <- "older rules"
  skip_if(inherits(try(fx$write(old), silent = TRUE), "try-error"), "product schema differs from the test fixture")
  df <- ORFik::ORFik.template.experiment()
  fits <- 0L
  local_mocked_bindings(rc_collection_dir = function(df) fx$coll,
                        differential_study_inputs = function(...) { fits <<- fits + 1L; stop("fit reached") })
  meta <- data.table::data.table(Run = c("r1", "r2"), study = c("s2", "s1"), ScientificName = BiocGenerics::organism(df))
  shiny::testServer(differential_server, args = list(subset = shiny::reactive(NULL), collection = shiny::reactive(df), metadata = meta), {
    # a study with a stored (here: stale) product is shown without a fit
    session$setInputs(source = "study", fdr_mode = "edger4", view = "2d", study = "s1", contrast = "CONDITION:a_vs_b")
    expect_identical(rc_product_info(study()$index)$status, "stale")
    expect_match(as.character(output$stored_state$html), "Stored result, not current", fixed = TRUE)  # QA 10 banner
    expect_identical(fits, 0L)
    # a study without one: empty state with the button, still no fit
    session$setInputs(study = "s2")
    html <- as.character(output$stored_state$html)
    expect_match(html, "No stored contrast for s2 (not precomputed)", fixed = TRUE)
    expect_match(html, "rc-empty", fixed = TRUE)
    expect_match(html, 'id="de-fit_live"|id="[^"]*fit_live"')
    expect_match(html, "Update plot", fixed = TRUE)
    expect_error(study())  # silent req: nothing to draw
    expect_identical(fits, 0L)
    # "Update plot" is the only way into the fit
    session$setInputs(fit_live = 1L)
    expect_identical(study_state()$error, "fit reached")
    expect_identical(fits, 1L)
    # ... and only for that study: s1 stays the stored table
    session$setInputs(study = "s1")
    expect_identical(rc_product_info(study()$index)$source, "precomputed")
    expect_identical(fits, 1L)
  })
})

test_that("QA 2026-12-14 03: the gene table export follows the table filter (one row, no row, no filter)", {
  tab <- data.table::data.table(gene = c("SEMA3F", "ATF4", "GCN2"), id = c("ENST1", "ENST2", "ENST3"), disome_log2FC = c(-3.48, 1, 2))
  all <- differential_table_export(tab)
  expect_false(all$filtered); expect_equal(nrow(all$data), 3L); expect_equal(all$suffix, "_table_all_3")
  # DT reports rows_all for every draw: without a search text or column filter the export is the whole table
  expect_equal(nrow(differential_table_export(tab, 1:3, "", list("", "", ""))$data), 3L)
  one <- differential_table_export(tab, 1L, "", list("SEMA3F", "", ""))
  expect_true(one$filtered); expect_equal(one$data$gene, "SEMA3F"); expect_equal(one$suffix, "_table_filtered_1_of_3")
  none <- differential_table_export(tab, integer(), "nothing matches", list("", "", ""))
  expect_true(none$filtered); expect_equal(nrow(none$data), 0L); expect_equal(names(none$data), names(tab))
  expect_equal(none$suffix, "_table_filtered_0_of_3")
  # stale or bad indices never export a row that is not in the table
  expect_equal(differential_table_export(tab, c(2L, 9L, NA), "a", NULL)$data$gene, "ATF4")
  f <- withr::local_tempfile(fileext = ".csv")
  data.table::fwrite(none$data, f)
  expect_equal(readLines(f), "gene,id,disome_log2FC")   # header only: an explicit empty export
  ui <- as.character(differential_ui("de"))
  expect_match(ui, "Filtered table (csv)", fixed = TRUE)
  expect_match(ui, "All measures of this contrast (csv)", fixed = TRUE)
  expect_false(grepl("Download table (csv)", ui, fixed = TRUE))
})

test_that("QA 2026-12-14 03: page server downloads the filtered rows under a distinct file name", {
  withr::local_options(list(RiboCrypt.differential_method = NULL, RiboCrypt.product_root = NULL, RiboCrypt.product_cache_mb = runif(1, 100, 200)))
  fx <- stored_fixture(withr::local_tempdir())
  skip_if(inherits(try(fx$write(differential_params()), silent = TRUE), "try-error"), "product schema differs from the test fixture")
  df <- ORFik::ORFik.template.experiment()
  local_mocked_bindings(rc_collection_dir = function(df) fx$coll)
  meta <- data.table::data.table(Run = c("r1", "r2"), study = c("s2", "s1"), ScientificName = BiocGenerics::organism(df))
  shiny::testServer(differential_server, args = list(subset = shiny::reactive(NULL), collection = shiny::reactive(df), metadata = meta), {
    session$setInputs(source = "study", fdr_mode = "edger4", view = "volcano", study = "s1", contrast = "CONDITION:a_vs_b",
                      shrunk = TRUE, mx = "rna")
    tab <- table()
    skip_if(nrow(tab) < 2L, "fixture table too small")
    full <- data.table::fread(output$download)
    expect_equal(nrow(full), nrow(tab))
    session$setInputs(table_rows_all = 2L, table_search = "", table_search_columns = c(tab$gene[2], rep("", ncol(tab) - 1L)))
    one <- data.table::fread(output$download)
    expect_equal(nrow(one), 1L); expect_equal(one$id, tab$id[2])
    expect_match(table_export()$suffix, "_table_filtered_1_of_")
    session$setInputs(table_rows_all = integer(), table_search = "zzz")
    expect_equal(nrow(table_export()$data), 0L)
  })
})

test_that("QA 08 precise CSV keeps displayed indices across rounded FDR ties", {
  w <- data.table::data.table(id = letters[1:3], gene = LETTERS[1:3],
    lfc_disome = c(-3.47726795671707, pi, NA_real_), padj_disome = c(.02104, .02101, .001))
  compact <- differential_table(w, "disome")
  exact <- differential_table(w, "disome", TRUE)
  expect_identical(exact$id, compact$id)
  expect_equal(compact$disome_log2FC[2], -3.48)
  f <- withr::local_tempfile()
  differential_write_precise(differential_table_export(exact, 2:3, "a")$data, f)
  got <- read.csv(f)
  expect_identical(got$id, c("a", "b"))
  expect_identical(got$disome_log2FC, w$lfc_disome[1:2])
  expect_match(as.character(differential_ui("d")), "d-download_precise")
})
test_that("QA 09 Differential identifiers follow the source and never replace CSV id", {
  tab <- data.table::data.table(gene = LETTERS[1:3], id = c("t2", "t1", "unknown"))
  values <- data.table::data.table(tx = c("t1", "t2"), gene_id = c("g1", "g2"))
  shown <- differential_identifiers(tab, "study", values, TRUE)
  expect_identical(shown$transcript_id, tab$id)
  expect_identical(shown$gene_id, c("g2", "g1", NA_character_))
  expect_identical(differential_identifiers(tab, "groups", values)$id, tab$id)
  expect_identical(differential_identifiers(tab, "atlas", display = TRUE)$gene_id, tab$id)
  expect_identical(names(tab), c("gene", "id"))
})
test_that("Differential: the loading note follows 'Update plot' draws, not every busy moment (no 1 cm jump every 5 s)", {
  # the 5 s unlock poll makes the server busy: a .rc-when-busy note above the plot showed and hid and moved the
  # plot ~30 px (Håkon 2026-12-16); same fix as the heatmap (rc_states_css(), test_megabrowser_draw_gate.R)
  html <- as.character(differential_ui("global-de"))
  expect_false(grepl("rc-when-busy", html, fixed = TRUE))
  expect_match(html, "rc-when-drawing", fixed = TRUE)
  expect_match(html, "id=\"global-de-g_run\"[^>]*data-rc-draw|data-rc-draw[^>]*id=\"global-de-g_run\"")
  expect_match(as.character(differential_stale_banner(list(built = "", reason = ""), shiny::NS("de"))), "data-rc-draw", fixed = TRUE)
})
