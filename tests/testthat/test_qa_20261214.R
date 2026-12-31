# QA 2026-12-14 (Codex live QA, morning 04 / 05 and daily D1): client pending state of results, QC study Run buttons,
# repeated view requests. 01 / 02 are in test_codon_atlas.R, 03 in test_differential_page.R, the browser check of D1
# in test_e2e_megabrowser_6c.R.

test_that("04 / D1: result_pending.js (summary + exports together; handoff waits for the redraw)", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript tests")
  withr::local_envvar(RIBOCRYPT_RESULT_PENDING_JS = system.file("js", "result_pending.js", package = "RiboCrypt"))
  result <- suppressWarnings(system2(node, c("--test", shQuote(test_path("js", "result-pending.cjs"))), stdout = TRUE, stderr = TRUE))
  expect_null(attr(result, "status"), info = paste(result, collapse = "\n"))
})

test_that("04: the Differential page marks its result inputs, summary and exports for the pending state", {
  ui <- as.character(differential_ui("de"))
  expect_match(ui, 'data-rc-pending-inputs="de-source de-study de-contrast de-atlas_contrast de-g_run"', fixed = TRUE)
  expect_match(ui, 'data-rc-pending-output="de-status"', fixed = TRUE)
  expect_match(ui, "rcResultPending", fixed = TRUE)                       # the script is in the page
  expect_equal(lengths(regmatches(ui, gregexpr("data-rc-pending-action=\"\"", ui, fixed = TRUE))), 4L)  # menu + 3 CSV links (QA 08 full-precision filtered CSV)
  expect_match(ui, '<a id="de-download"[^>]*data-rc-pending-action|data-rc-pending-action[^>]*id="de-download"')
  expect_match(ui, "rc-result-pending .rc-diff-summary > .shiny-html-output{position:absolute; visibility:hidden}", fixed = TRUE)
})

test_that("D1: the Heatmap handoff waits for the heatmap output", {
  src <- paste(deparse(browser_allsamp_ui), collapse = "\n")
  expect_match(src, '`data-rc-pending-recalc` = ns("myPlotlyPlot")', fixed = TRUE)
  expect_match(src, 'actionButton(ns("to_metaloci")', fixed = TRUE)
  expect_match(src, '"result_pending.js"', fixed = TRUE)
  srv <- paste(deparse(browser_allsamp_server), collapse = "\n")
  expect_match(srv, "rc_emit_view_request(view_request, rc_view_request(\"meta_loci\"", fixed = TRUE)
  expect_match(srv, "session$onFlushed(function() showNotification(h$note", fixed = TRUE)
})

test_that("D1: a view request equal to the previous one still reaches the app (rc_emit_view_request)", {
  shiny::testServer(function(input, output, session) {
    rv <- shiny::reactiveVal(NULL); old <- shiny::reactiveVal(NULL)
    seen <- 0L; seen_old <- 0L
    shiny::observe({ if (!is.null(rv())) seen <<- seen + 1L })
    shiny::observe({ if (!is.null(old())) seen_old <<- seen_old + 1L })
    r <- rc_view_request("meta_loci", rc_subset(list(`Plotted in Heatmap` = c("SRR1", "SRR2")), "Homo sapiens"), locus = "ENST1",
                         locus_set = list(source = "stored", id = "TIS"))
    session$flushReact()
    for (i in 1:2) { rc_emit_view_request(rv, r); old(r); session$flushReact() }
    expect_equal(seen, 2L)       # both clicks navigate
    expect_equal(seen_old, 1L)   # the plain reactiveVal dropped the second, identical request (the D1 bug)
    expect_identical(shiny::isolate(rv()), r)
  }, {})
})

test_that("05: QC study table Run cells are keyboard buttons that open the library; text, sort and search unchanged", {
  b <- qc_run_open_buttons(c("SRR14421803", "ERR1<x>"), "qc-open_run")
  expect_match(b[1], '^<button type="button" [^>]*data-run="SRR14421803"[^>]*>SRR14421803</button>$')
  expect_match(b[1], 'aria-label="Open library SRR14421803"', fixed = TRUE)
  expect_match(b[1], "event.stopPropagation();Shiny.setInputValue('qc-open_run'", fixed = TRUE)
  expect_match(b[2], ">ERR1&lt;x&gt;</button>", fixed = TRUE)           # escaped
  expect_identical(gsub("<[^>]*>", "", b[1]), "SRR14421803")             # what search / sort see
  runs <- c("SRR3", "SRR1", "SRR2")
  expect_identical(order(qc_run_open_buttons(runs, "x")), order(runs))
  expect_true(is.na(qc_run_open_buttons(NA_character_, "x")))
})

test_that("05: the QC study server opens a library from the Run button and from a row click", {
  src <- paste(deparse(body(qc_explorer_server)), collapse = "\n")
  expect_match(src, "observeEvent(input$open_run", fixed = TRUE)
  expect_match(src, "observeEvent(input$study_table_rows_selected", fixed = TRUE)
  expect_match(src, 'escape = setdiff(names(t), "Run")', fixed = TRUE)
})
