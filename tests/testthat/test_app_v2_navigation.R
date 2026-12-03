# App v2 wiring: shared subset, level outputs back to the selector, view requests between tabs.

test_that("view requests map to the existing tab values", {
  s <- rc_subset(list(A = "SRR1", B = "SRR2"), "Homo sapiens", label = "AB")
  expect_identical(rc_view_request_tab(rc_view_request("single_locus", s, locus = "ENST1")), "MegaBrowser")
  # Select's level chooser: "Single locus" opens Tracks (Håkon 2026-12-03); view requests keep their target
  expect_identical(RiboCrypt:::rc_level_chooser_tab("single_locus"), "browser")
  expect_identical(RiboCrypt:::rc_level_chooser_tab("meta_loci"), "metalocus")
  expect_identical(RiboCrypt:::rc_level_chooser_tab("global"), "global")
  expect_identical(rc_view_request_tab(rc_view_request("single_locus", s, locus = "ENST1", target = "browser")), "browser")  # Tracks (Select > Browse removed)
  expect_identical(rc_view_request_tab(rc_view_request("meta_loci", s, locus_set = list(source = "stored", id = "TIS"))), "metalocus")
  expect_identical(rc_view_request_tab(rc_view_request("global", s)), "global")
  expect_setequal(names(rc_level_tabs()), rc_view_levels())
})

test_that("old megabrowser URLs with a motif open Meta-loci; other URLs give no request", {
  r <- rc_view_request_from_url(list(), "#MegaBrowser?motif=TIS")
  expect_true(is_rc_view_request(r))
  expect_identical(r$level, "meta_loci")
  expect_identical(r$locus_set$id, "TIS")
  expect_identical(rc_view_request_from_url(list(motif = "PP"), "#MegaBrowser")$locus_set$id, "PP")
  expect_null(rc_view_request_from_url(list(gene = "ATF4", dff = "x"), "#browser"))
  expect_null(rc_view_request_from_url(list(), "#Observatory?obs_state=abc"))
  expect_null(rc_view_request_from_url(list(), NULL))
  s <- rc_subset(list(A = "SRR1", B = "SRR2"), "Homo sapiens", label = "AB")
  q <- shiny::parseQueryString(rc_view_request_url(rc_view_request("single_locus", s, locus = "ENST1")))
  r2 <- rc_view_request_from_url(q, "#MegaBrowser")
  expect_identical(r2$subset$hash, s$hash)
  expect_identical(r2$locus$id, "ENST1")
})

test_that("module outputs and requests update the shared state and switch tab", {
  tabs <- character()
  testthat::local_mocked_bindings(rc_switch_tab = function(session, tab) tabs <<- c(tabs, tab), .package = "RiboCrypt")
  s <- rc_subset(list(A = c("SRR1", "SRR3"), B = "SRR2"), "Homo sapiens", label = "AB")
  lasso <- rc_subset(list(Selected = "SRR1"), "Homo sapiens", label = "lasso")
  server <- function(input, output, session) {
    v2 <- rc_app_v2_state()
    mb_out <- shiny::reactiveVal(NULL); gl_out <- shiny::reactiveVal(NULL)
    req <- shiny::reactiveVal(NULL); metrics <- shiny::reactiveVal(NULL)
    rc_connect_level(v2, list(subset_out = mb_out, view_request = req), subset_to = "clusters", session = session)
    rc_connect_level(v2, list(subset_out = gl_out, metrics_out = metrics), session = session)
  }
  shiny::testServer(server, {
    mb_out(s); session$flushReact()
    expect_identical(v2$clusters()$hash, s$hash)      # megabrowser clusters: offered, not activated
    expect_null(v2$subset_back())
    gl_out(lasso); session$flushReact()
    expect_identical(v2$subset_back()$hash, lasso$hash)  # global lasso: activated in the selector
    metrics(data.table::data.table(Run = "SRR1", metaloci_peak = 2)); session$flushReact()
    expect_equal(v2$metrics()$metaloci_peak, 2)
    req(rc_view_request("meta_loci", s, locus_set = list(source = "stored", id = "TIS"))); session$flushReact()
    expect_identical(v2$subset()$hash, s$hash)
    expect_identical(v2$request()$level, "meta_loci")
    # a track-browser request does not replace the shared subset
    req(rc_view_request("single_locus", rc_subset(list(Library = "SRR2"), "Homo sapiens"), locus = "ENST1", target = "browser"))
    session$flushReact()
    expect_identical(v2$subset()$hash, s$hash)
    expect_identical(v2$request()$target, "browser")
  })
  expect_identical(tabs, c("metalocus", "browser"))
})

test_that("global_metrics_join adds numeric per-library metrics by Run", {
  m <- data.table::data.table(Run = c("SRR1", "SRR2"), pause_PP = c(1, 2))
  x <- data.table::data.table(Run = c("SRR2", "SRR9"), metaloci_peak = c(5, 6), locus_set = "TIS")
  j <- global_metrics_join(m, x)
  expect_identical(j$Run, m$Run)
  expect_equal(j$metaloci_peak, c(NA, 5))
  expect_false("locus_set" %in% names(j))
  expect_identical(global_metrics_join(m, NULL), m)
})

test_that("collection products: collection directory first, option second", {
  dir <- withr::local_tempdir()
  coll <- file.path(dir, "all_samples-Homo_sapiens"); dir.create(file.path(coll, "app_products"), recursive = TRUE)
  stage <- file.path(dir, "stage"); dir.create(stage)
  file.create(file.path(stage, "codon_dwell.fst"))
  expect_equal(rc_collection_product_path(coll, "codon_dwell.fst", stage), file.path(stage, "codon_dwell.fst"))
  expect_equal(rc_collection_product_path(coll, "codon_dwell.fst", c(`all_samples-Homo_sapiens` = file.path(stage, "codon_dwell.fst"))),
               file.path(stage, "codon_dwell.fst"))
  expect_null(rc_collection_product_path(coll, "codon_dwell.fst", c(`all_samples-Mus_musculus` = stage)))
  file.create(file.path(coll, "app_products", "codon_dwell.fst"))
  expect_equal(rc_collection_product_path(coll, "codon_dwell.fst", stage), file.path(coll, "app_products", "codon_dwell.fst"))
  expect_null(rc_collection_product_path(NULL, "ortholog_table.fst", NULL))
  expect_equal(global_dwell_path("all_samples-Homo_sapiens", option = NULL, collection_dir = coll),
               file.path(coll, "app_products", "codon_dwell.fst"))
  expect_match(rc_missing_product_message("codon_dwell", "RiboCrypt.dwell_store"), "collection_products_update")
})

# ---- Phase 2 (PLAN_PHASE2.md sections 1, 2, 8) ----

test_that("phase 2 levels map to their tabs", {
  expect_identical(rc_view_request_tab(rc_view_request("translons", organism = "Homo sapiens")), "Predicted Translons")
  expect_identical(rc_view_request_tab(rc_view_request("qc", run = "SRR1")), "qc")
  expect_identical(rc_view_request_tab(rc_view_request("data", study = "GSE1")), "Studies")
  expect_identical(rc_view_request_tab(rc_view_request("data", run = "SRR1")), "Samples")
  expect_identical(rc_view_request_tab(rc_view_request("single_locus", locus = list(id = "ENSG1", gene = "ENSG1"),
                                                       target = "ortholog")), "ortholog")
  expect_setequal(names(rc_level_tabs()), rc_view_levels())
})

test_that("every removed tab value / hash redirects to a page of the phase 2 navbar", {
  navbar <- c("home", "Observatory", "browser", "MegaBrowser", "ortholog", "metalocus", "global",
              "Differential expression", "Translation", "codon_atlas", "Predicted Translons", "qc",
              "Samples", "Studies", "tutorial")
  old <- c(`SRA search` = "Studies", UMAP = "Observatory", `FastQ report` = "qc", `Frame bias` = "qc",
           `QC / metadata` = "Studies", Tutorial = "tutorial")
  for (o in names(old)) expect_identical(rc_legacy_tab(o), old[[o]], info = o)
  expect_true(all(rc_legacy_tab_redirects() %in% navbar))
  # kept tab values are not redirected
  for (kept in c("Samples", "Studies", "Predicted Translons", "browser", "MegaBrowser", "Observatory", "tutorial"))
    expect_identical(rc_legacy_tab(kept), kept)
  # the hash form of old links (as read by reactive_url: getPageFromURL decodes %20)
  expect_identical(rc_legacy_tab(getPageFromURL(url = "#SRA%20search")), "Studies")
  expect_identical(rc_legacy_tab(getPageFromURL(url = "#Frame%20bias")), "qc")
  expect_identical(rc_legacy_tab(getPageFromURL(url = "#FastQ%20report")), "qc")
  expect_identical(rc_legacy_tab(getPageFromURL(url = "#UMAP")), "Observatory")
  expect_identical(rc_legacy_tab(getPageFromURL(url = "#Samples")), "Samples")
  expect_identical(rc_legacy_tab(getPageFromURL(url = "#Predicted%20Translons")), "Predicted Translons")
  expect_identical(rc_legacy_tab(getPageFromURL(url = "#MegaBrowser?motif=TIS")), "MegaBrowser")
  expect_identical(rc_legacy_tab(""), "")
  expect_null(rc_legacy_tab(NULL))
  # the browser URL API (?dff=&gene=) is not a view request: it keeps opening the browser
  expect_null(rc_view_request_from_url(list(dff = "all_merged-Homo_sapiens", gene = "ATF4"), ""))
})

test_that("share-link URLs of the new levels round-trip, collection= is read when it is a collection", {
  for (r in list(rc_view_request("qc", run = "SRR1049093"), rc_view_request("data", study = "GSE91068"),
                 rc_view_request("translons", translon = "pep1", organism = "Homo sapiens"))) {
    q <- shiny::parseQueryString(rc_view_request_url(r))
    back <- rc_view_request_from_url(q, "")
    expect_identical(back$level, r$level)
    for (f in rc_view_request_fields()) expect_identical(back[[f]], r[[f]])
  }
  cols <- c("all_samples-Homo_sapiens", "all_samples-Saccharomyces_cerevisiae")
  expect_identical(rc_url_collection(list(collection = "all_samples-Homo_sapiens"), cols), "all_samples-Homo_sapiens")
  expect_null(rc_url_collection(list(collection = "all_samples-Nope"), cols))
  expect_null(rc_url_collection(list(), cols))
})

test_that("home selection and URL collections become a collection request for Select", {
  tabs <- character()
  testthat::local_mocked_bindings(rc_switch_tab = function(session, tab) tabs <<- c(tabs, tab), .package = "RiboCrypt")
  shiny::testServer(function(input, output, session) { v2 <- rc_app_v2_state() }, {
    rc_request_collection(v2, "all_samples-Homo_sapiens", session)
    rc_request_collection(v2, "all_samples-Homo_sapiens", session)
    expect_identical(v2$collection_request()$name, "all_samples-Homo_sapiens")
    expect_identical(v2$collection_request()$n, 2L)   # a repeated click fires again
    # a QC request for another organism's library asks for that organism's collection
    rc_apply_view_request(v2, rc_view_request("qc", run = "SRR1049093", organism = "Saccharomyces cerevisiae"), session)
    expect_identical(v2$collection_request()$name, "all_samples-Saccharomyces_cerevisiae")
    expect_identical(v2$request()$run, "SRR1049093")
  })
  expect_identical(tabs, c("Observatory", "Observatory", "qc"))
})

test_that("current views of the levels give share requests; meta-loci inputs map to a locus set", {
  expect_identical(rc_metalocus_input_locus_set("stored", motif = "TIS"), list(source = "stored", id = "TIS"))
  expect_identical(rc_metalocus_input_locus_set("annotation", class = "uORF", anchor = "stop"),
                   list(source = "annotation", id = "uORF", anchor = "stop"))
  expect_null(rc_metalocus_input_locus_set("upload"))
  expect_null(rc_metalocus_input_locus_set(NULL))
  shiny::testServer(function(input, output, session) {
    v2 <- rc_app_v2_state(); views <- rc_level_current_views(input, v2)
  }, {
    session$setInputs(`browser_allsamp-tx` = "ENST00000337304", `metalocus-source` = "stored", `metalocus-motif` = "TTS",
                      `qc-tabs` = "library", `qc-run` = "SRR1")
    expect_identical(views$single_locus()$locus$id, "ENST00000337304")
    expect_identical(views$meta_loci()$locus_set$id, "TTS")
    expect_identical(views$global()$level, "global")
    expect_identical(views$qc()$run, "SRR1")
    expect_identical(views$translons()$level, "translons")
    v2$views$translons <- rc_view_request("translons", organism = "Homo sapiens", translon = "pep1")
    expect_identical(views$translons()$translon, "pep1")
    session$setInputs(`qc-tabs` = "study", `qc-study` = "PRJNA1")
    expect_identical(views$qc()$study, "PRJNA1")
  })
})

test_that("translon and ortholog request helpers", {
  ex <- c("all_merged-Homo_sapiens", "all_merged-Mus_musculus")
  expect_identical(translon_request_experiment("Mus musculus", ex), "all_merged-Mus_musculus")
  expect_null(translon_request_experiment("Danio rerio", ex))
  expect_identical(translon_request_experiment(NULL, ex, current = "all_merged-Mus_musculus"), "all_merged-Mus_musculus")
  expect_identical(translon_request_experiment(NULL, ex), "all_merged-Homo_sapiens")
  expect_identical(translon_request_experiment(NULL, rev(ex)), "all_merged-Homo_sapiens")
  x <- data.table::data.table(ID = c("pep1", "pep2"), v = 1:2)
  expect_identical(translon_request_row(x, "PEP2")$v, 2L)
  expect_null(translon_request_row(x, "pep9"))
  g <- data.table::data.table(gene_id = c("ENSG1", "ENSG2"), symbol = c("XBP1", NA))
  expect_identical(ortholog_request_gene(c("ENSG2", "x"), g), "ENSG2")
  expect_identical(ortholog_request_gene(c(NA, "xbp1"), g), "ENSG1")
  expect_true(is.na(ortholog_request_gene("nope", g)))
  expect_identical(app_search_classify("pep12")$type, "translon")
  expect_identical(app_search_classify("pep12")$value, "pep12")
})

test_that("study search key maps GEO ids to the BioProject of the Studies table", {
  meta <- data.table::data.table(study_accession = "GSE1", BioProject = "PRJNA9", Run = "SRR1")
  expect_identical(rc_study_search_key("GSE1", meta, "PRJNA9-Homo_sapiens"), "PRJNA9")
  expect_identical(rc_study_search_key("PRJNA9", meta, "PRJNA9-Homo_sapiens"), "PRJNA9")
  expect_identical(rc_study_search_key("GSE2", meta, character()), "GSE2")
})

test_that("phone rule: one user-agent regex", {
  expect_true(rc_is_cellphone_ua("Mozilla/5.0 (Linux; Android 14; Pixel 8)"))
  expect_true(rc_is_cellphone_ua("Mozilla/5.0 (iPhone; CPU iPhone OS 17_0)"))
  expect_false(rc_is_cellphone_ua("Mozilla/5.0 (X11; Linux x86_64)"))
  expect_false(rc_is_cellphone_ua(NULL))
})

test_that("app cache option and share-link tab wrapper", {
  old <- shiny::getShinyOption("cache")
  on.exit(shiny::shinyOptions(cache = old), add = TRUE)
  expect_equal(rc_app_cache_setup(16), 16)
  expect_equal(shiny::getShinyOption("cache")$info()$max_size, 16 * 1024^2)
  expect_null(rc_app_cache_setup(0))
  tab <- rc_with_share_link(shiny::tabPanel("X", value = "x", shiny::p("zzbodymarker")), "share_x")
  html <- htmltools::renderTags(tab)$html
  expect_match(html, 'id="share_x-copy"', fixed = TRUE)
  expect_lt(regexpr("share_x-copy", html), regexpr("zzbodymarker", html))
})

test_that("subset_index product gives per-level library coverage for the level chooser", {
  dir <- file.path(tempfile("coll"), "all_samples-Test")
  dir.create(file.path(dir, "app_products"), recursive = TRUE)
  expect_null(rc_subset_index(dir, option = NULL))
  idx <- data.frame(Run = c("R1", "R2", "R3"), collection_index = 1:3, study = "S", study_libraries = 3L,
                    in_megafst = c(TRUE, TRUE, FALSE), in_motif = TRUE, in_frames = c(TRUE, FALSE, FALSE),
                    in_counts = TRUE)
  fst::write_fst(idx, file.path(dir, "app_products", "subset_index.fst"))
  index <- rc_subset_index(dir, option = NULL)
  expect_equal(nrow(index), 3L)
  txt <- rc_subset_level_coverage(index, c("R1", "R2", "R3"))
  expect_match(txt, "Single locus (MegaBrowser) 2 of 3", fixed = TRUE)
  expect_match(txt, "Meta-loci all", fixed = TRUE)
  expect_match(txt, "QC frames 1 of 3", fixed = TRUE)
  # runs missing from the index count as unavailable
  expect_match(rc_subset_level_coverage(index, c("R1", "X")), "Meta-loci 1 of 2", fixed = TRUE)
  expect_null(rc_subset_level_coverage(NULL, "R1"))
  # option fallback (folder) when the collection has no product
  other <- file.path(tempfile("coll"), "all_samples-Other")
  expect_equal(nrow(rc_subset_index(other, option = file.path(dir, "app_products"))), 3L)
})

# Phase 3, T3: browser history (one entry per tab switch, Back / Forward only select the tab)
test_that("a tab switch is one history entry with the tab in the hash", {
  expect_identical(RiboCrypt:::rc_history_entry("qc"), "?#qc")
  expect_identical(RiboCrypt:::rc_history_entry("MegaBrowser", "?level=single_locus&locus=ENST1"),
                   "?level=single_locus&locus=ENST1#MegaBrowser")
  expect_identical(RiboCrypt:::rc_history_entry("qc", "level=qc&run=SRR1#old"), "?level=qc&run=SRR1#qc")
  a <- RiboCrypt:::rc_history_action("browser", "qc", "browser")
  expect_identical(a, list(mode = "push", entry = "?#qc"))
  # first switch away from the landing entry (no hash yet)
  expect_identical(RiboCrypt:::rc_history_action("", "qc", "browser")$mode, "push")
})

test_that("Back / Forward and the landing entry add no history entry", {
  # hash already names the tab: the switch came from the URL (Back / Forward / start)
  expect_identical(RiboCrypt:::rc_history_action("qc", "qc", "browser")$mode, "none")
  # an old hash that redirects to the tab
  expect_identical(RiboCrypt:::rc_history_action("FastQ report", "qc", "browser")$mode, "none")
  # Back to the landing entry (no hash) selects the landing tab without a new entry
  expect_identical(RiboCrypt:::rc_history_action("", "browser", "browser")$mode, "none")
  expect_identical(RiboCrypt:::rc_history_action("tutorial", "qc", "browser", from_history = TRUE)$mode, "none")
  expect_identical(RiboCrypt:::rc_history_action("qc", NULL, "browser")$mode, "none")
})

test_that("a view request's query travels in the entry of its tab switch", {
  a <- RiboCrypt:::rc_history_action("Predicted Translons", "MegaBrowser", "browser",
                                     pending = list(query = "?level=single_locus&locus=ENST1", mode = "push"))
  expect_identical(a, list(mode = "push", entry = "?level=single_locus&locus=ENST1#MegaBrowser"))
  # the request read from the URL at start replaces the landing entry (no second entry)
  a <- RiboCrypt:::rc_history_action("", "Predicted Translons", "browser",
                                     pending = list(query = "?level=translons&translon=pep1", mode = "replace"))
  expect_identical(a, list(mode = "replace", entry = "?level=translons&translon=pep1#Predicted Translons"))
})

test_that("reactive_url no longer replaces the entry with '?' before the push", {
  src <- paste(deparse(RiboCrypt:::reactive_url), collapse = "\n")
  expect_false(grepl('updateQueryString("?", mode = "replace"', src, fixed = TRUE))
  expect_true(grepl("rc_history_action", src, fixed = TRUE))
})

test_that("popstate is reported to Shiny as a hash change (entries of view requests differ in the query)", {
  js <- RiboCrypt:::rc_history_js()
  expect_match(js, "popstate", fixed = TRUE)
  expect_match(js, "trigger('hashchange')", fixed = TRUE)
})
