# Selection flow cleanup (workstream F, 2026-12-03): Heatmap static (ComplexHeatmap) view retired,
# Tracks "Copy link" carries the selection, RiboCrypt modebar icon has a valid viewBox.

test_that("the static ComplexHeatmap heatmap view and its helpers are gone", {
  ns <- asNamespace("RiboCrypt")
  for (f in c("mb_static_subplot_shiny", "mb_mid_image_shiny", "megabrowser_complex_heatmap",
              "plotly_image_from_plot", "megabrowser_ordered_matrix", "get_meta_browser_plot_full_shiny",
              "observatory_selection_cache_key"))
    expect_false(exists(f, envir = ns, inherits = FALSE), info = f)
  expect_false("ComplexHeatmap" %in% names(getNamespaceImports(ns)))
  expect_null(formals(RiboCrypt:::get_meta_browser_plot)$plotType)
})

test_that("the Heatmap settings have no renderer choice", {
  ui <- paste(deparse(body(RiboCrypt:::browser_allsamp_ui), width.cutoff = 500L), collapse = "\n")
  expect_no_match(ui, "plotType", fixed = TRUE)
  expect_no_match(ui, "ComplexHeatmap", fixed = TRUE)
  server <- paste(deparse(body(RiboCrypt:::browser_allsamp_server), width.cutoff = 500L), collapse = "\n")
  expect_no_match(server, "plotType", fixed = TRUE)
  expect_no_match(server, "mb_subplot_static", fixed = TRUE)
})

test_that("Tracks Copy link carries the drawn selection, else the classic browser link", {
  groups <- rc_subset(list(A = c("SRR1", "SRR2"), B = "SRR3", C = c("SRR4", "SRR5")), "Homo sapiens", label = "three groups")
  inp <- list(dff = "all_merged-Homo_sapiens", gene = "ATF4-ENSG00000128272", tx = "ENST00000337304",
              library = "RFP_lib", unique_align = FALSE, display_mode = "manual", frames_type = "columns",
              kmer = 1, log_scale = FALSE, colors = "default", summary_track = FALSE)
  url <- RiboCrypt:::rc_browser_selection_share_url(inp, "http://host:1", groups, "all_samples-Homo_sapiens")
  expect_match(url, "^http://host:1\\?level=single_locus")
  parsed <- RiboCrypt:::app_share_link_parse(url)
  expect_equal(parsed$request$target, "browser")
  expect_equal(parsed$request$locus$id, "ENST00000337304")
  expect_equal(parsed$request$subset$hash, groups$hash)
  expect_equal(names(parsed$request$subset$groups), c("A", "B", "C"))
  expect_equal(parsed$collection, "all_samples-Homo_sapiens")
  q <- shiny::parseQueryString(sub("^[^?]*\\?", "", url))
  # display settings for browser_specific_url_checker(); the request (not gene / library / go) draws
  expect_equal(q$frames_type, "columns"); expect_equal(q$kmer, "1"); expect_equal(q$dff, "all_merged-Homo_sapiens")
  for (k in c("gene", "tx", "library", "go")) expect_null(q[[k]], info = k)

  # server: selection active -> level link; no selection -> classic ?dff=&gene=&tx=&library= link
  local_mocked_bindings(getHostFromURL = function(session) "http://host:1",
                        getPageFromURL = function(session, ...) "#browser", .package = "RiboCrypt")
  for (with_sel in c(TRUE, FALSE)) {
    sel <- list(active = shiny::reactive(if (with_sel) list(collection = NULL)),
                subset = shiny::reactive(if (with_sel) groups))
    module <- function(id) shiny::moduleServer(id, function(input, output, session)
      RiboCrypt:::rc_browser_share_server(input, session, sel))
    shiny::testServer(module, args = list(id = "browser"), {
      do.call(session$setInputs, inp)  # (inside testServer, `input` is the module's input)
      session$setInputs(`share-copy` = 1)
      text <- session$returned()
      if (with_sel) {
        expect_equal(RiboCrypt:::app_share_link_parse(text)$request$subset$hash, groups$hash)
      } else {
        expect_match(text, "dff=all_merged-Homo_sapiens&gene=ATF4", fixed = TRUE)
        expect_match(text, "library=RFP_lib", fixed = TRUE)
      }
    })
  }
})

test_that("the RiboCrypt modebar icon defines its viewBox (no 'viewBox 0 0 NaN')", {
  p <- RiboCrypt:::addToImageButtonOptions(plotly::plot_ly(x = 1, y = 1, type = "scatter", mode = "markers"),
                                            "f", 100, 100)
  icon <- p$x$config$modeBarButtonsToAdd[[1]]$icon
  expect_true(is.numeric(icon$width) && icon$width > 0)
  expect_true(is.numeric(icon$height) && icon$height > 0)
  expect_true(nzchar(icon$path))
})
