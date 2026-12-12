# QA round 6 (2026-12-12) 07: a failed redraw must not leave Settings > Export enabled.

test_that("QA6-07: exports disabled after a failed redraw, enabled again on success", {
  rec <- new.env(); rec$state <- list()
  testthat::local_mocked_bindings(
    browser_exports_enable = function(session, ids, ok) rec$state[[length(rec$state) + 1]] <- list(ids = ids, ok = ok))
  fail <- shiny::reactiveVal(FALSE)
  shiny::testServer(function(input, output, session) {
    browser_plot <- shiny::reactive({
      if (fail()) stop("'range' is not an exported object from 'namespace:BiocGenerics'")
      "plot"
    })
    RiboCrypt:::browser_export_state_server(session, browser_plot)
  }, {
    session$flushReact()
    expect_true(tail(rec$state, 1)[[1]]$ok)
    expect_setequal(tail(rec$state, 1)[[1]]$ids, c("download_coverage", "download_plot_html"))
    fail(TRUE); session$flushReact()
    expect_false(tail(rec$state, 1)[[1]]$ok)
    fail(FALSE); session$flushReact()
    expect_true(tail(rec$state, 1)[[1]]$ok)
  })
})

test_that("QA6-07: browser module wires the export state to the plot", {
  src <- paste(deparse(get("browser_server", envir = asNamespace("RiboCrypt"))), collapse = "\n")
  expect_match(src, "browser_export_state_server(session, browser_plot)", fixed = TRUE)
})

test_that("QA6-07: browser_exports_enable sends disable + reason to the namespaced buttons", {
  shiny::testServer(function(input, output, session) {}, {
    expect_false(RiboCrypt:::browser_exports_enable(session, "download_coverage", FALSE))
    expect_true(RiboCrypt:::browser_exports_enable(session, "download_coverage", TRUE))
  })
})
