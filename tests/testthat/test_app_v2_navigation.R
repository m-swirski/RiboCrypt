# App v2 wiring: shared subset, level outputs back to the selector, view requests between tabs.

test_that("view requests map to the existing tab values", {
  s <- rc_subset(list(A = "SRR1", B = "SRR2"), "Homo sapiens", label = "AB")
  expect_identical(rc_view_request_tab(rc_view_request("single_locus", s, locus = "ENST1")), "MegaBrowser")
  expect_identical(rc_view_request_tab(rc_view_request("single_locus", s, locus = "ENST1", target = "browser")), "Observatory")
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
  expect_identical(tabs, c("metalocus", "Observatory"))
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
