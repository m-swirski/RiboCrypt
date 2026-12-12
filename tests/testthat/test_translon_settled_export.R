# QA round 2, 03: "CSV (page)" clicked while the server-side filter is pending saved the previous page.
test_that("translon page exports wait for a pending filter (node)", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript tests")
  a <- withr::local_tempfile(fileext = ".js"); t <- withr::local_tempfile(fileext = ".js")
  writeLines(as.character(translon_settled_export_action("csv")), a)
  writeLines(translon_pending_tracker_js(), t)
  withr::local_envvar(RC_ACTION_JS = a, RC_TRACKER_JS = t)
  res <- suppressWarnings(system2(node, c("--test", shQuote(test_path("js", "translon-settled-export.cjs"))),
                                  stdout = TRUE, stderr = TRUE))
  expect_null(attr(res, "status"), info = paste(res, collapse = "\n"))
})

test_that("both page export buttons of the translon table use the settled action", {
  expect_match(as.character(translon_settled_export_action("excel")), "excelHtml5", fixed = TRUE)
  src <- deparse(body(render_translon_datatable))
  expect_equal(sum(grepl("translon_settled_export_action", src)), 2L)
  expect_true(any(grepl("translon_pending_tracker_js", src)))
})
