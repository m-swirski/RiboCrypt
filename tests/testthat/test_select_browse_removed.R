# Select > Browse removed (Selection flow, workstream B, 2026-12-03): Single locus > Tracks (tab "browser")
# is the one track browser. Every request that opened Browse now switches to tab "browser" and leaves
# the request object intact in v2$request for browser_server (workstream A).

one <- rc_subset(list(Library = "SRR1"), "Homo sapiens", label = "SRR1")

test_that("track requests of every origin target tab 'browser'", {
  tab <- RiboCrypt:::rc_view_request_tab
  locus <- list(id = "ENST00000337304", gene = "ATF4-ENSG00000128272")
  # MegaBrowser "Open in track browser" and gene card jump_browser build this request
  expect_equal(tab(rc_view_request("single_locus", one, locus = locus$id, target = "browser")), "browser")
  # app search (gene target single_locus) and table row actions ("tracks")
  expect_equal(tab(RiboCrypt:::app_search_gene_request(locus$id, locus$gene, target = "single_locus")), "browser")
  expect_equal(tab(RiboCrypt:::rc_open_in_request("tracks", run = "SRR1", organism = "Homo sapiens", locus = locus)), "browser")
  # mode alias and the Heatmap / Select / Ortholog targets are unchanged
  expect_equal(tab(rc_view_request("single_locus", locus = "ENST1", target = "tracks")), "browser")
  expect_equal(tab(rc_view_request("single_locus", locus = "ENST1")), "MegaBrowser")
  expect_equal(tab(rc_view_request("single_locus", locus = "ENSG1", target = "ortholog")), "ortholog")
  expect_equal(tab(rc_view_request("select", one)), "Observatory")
  expect_equal(tab(rc_view_request("select", one, tab = "Browse")), "browser")
  # Select has no sub-tab input any more
  expect_false("select" %in% names(RiboCrypt:::rc_view_subtab_inputs()))
})

test_that("rc_apply_view_request switches to Tracks and keeps the request (locus + subset) for the browser", {
  tabs <- character()
  local_mocked_bindings(updateNavbarPage = function(session, inputId, selected = NULL) tabs <<- c(tabs, selected),
                        updateTabsetPanel = function(...) stop("no sub-tab expected"), .package = "shiny")
  shiny::testServer(function(input, output, session) {
    session$userData$v2 <- RiboCrypt:::rc_app_v2_state()
  }, {
    v2 <- session$userData$v2
    r <- rc_view_request("single_locus", one, locus = "ENST00000337304", target = "browser")
    shiny::isolate(RiboCrypt:::rc_apply_view_request(v2, r, session))
    expect_equal(tail(tabs, 1), "browser")
    got <- shiny::isolate(v2$request())
    expect_equal(got$target, "browser"); expect_equal(got$locus$id, "ENST00000337304")
    expect_equal(got$subset$hash, one$hash)
    expect_null(shiny::isolate(v2$subset()))  # a one-off track subset does not replace the active selection
    # an old ?level=select&tab=Browse link without locus: Tracks, its subset becomes the active selection
    old <- RiboCrypt:::rc_view_request_from_url(list(level = "select", tab = "Browse",
      subset = RiboCrypt:::rc_url_pack(RiboCrypt:::rc_subset_to_json(one))))
    shiny::isolate(RiboCrypt:::rc_apply_view_request(v2, old, session))
    expect_equal(tail(tabs, 1), "browser")
    expect_equal(shiny::isolate(v2$subset())$hash, one$hash)
  })
})

test_that("the Browse module and its helpers are gone; Select keeps the selector", {
  ns <- asNamespace("RiboCrypt")
  for (f in c("observatory_browser_server", "observatory_browser_ui", "observatory_view_routing",
              "observatory_browser_ready_to_kickoff", "apply_observatory_browser_url_state",
              "observatory_browser_url_defaults", "make_observatory_url"))
    expect_false(exists(f, envir = ns, inherits = FALSE), info = f)
  html <- as.character(RiboCrypt:::observatory_ui("observatory", data.frame(name = "exp-a"),
                                                  c(default_experiment_meta = "exp-a")))
  expect_match(html, "observatory-selector-", fixed = TRUE)
  expect_no_match(html, "browser_obs", fixed = TRUE)
  # the track view's share link reads Tracks' isoform input
  st <- RiboCrypt:::rc_app_v2_state()
  views <- RiboCrypt:::rc_level_current_views(list(`browser-tx` = "ENST00000337304"), st)
  tr <- shiny::isolate(views$tracks())
  expect_equal(tr$target, "browser"); expect_equal(tr$locus$id, "ENST00000337304")
  expect_null(shiny::isolate(RiboCrypt:::rc_level_current_views(list(), st)$tracks()))
})
