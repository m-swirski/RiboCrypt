# QA 2026-12-12 #20: without WebGL the app shows one capability notice, not one plotly overlay per graph.
test_that("no-WebGL overlays collapse to one dismissible notice", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript tests")
  withr::local_envvar(RIBOCRYPT_NO_WEBGL_JS = system.file("js", "no_webgl_notice.js", package = "RiboCrypt"))
  result <- suppressWarnings(system2(node, c("--test", shQuote(test_path("js", "no-webgl-notice.cjs"))), stdout = TRUE, stderr = TRUE))
  expect_null(attr(result, "status"), info = paste(result, collapse = "\n"))
})

test_that("the no-WebGL script is in the app head", {
  tag <- as.character(RiboCrypt:::rc_no_webgl_notice_script())
  expect_match(tag, "rcNoWebglBound", fixed = TRUE)
  expect_match(tag, "no-webgl", fixed = TRUE)
  app <- paste(deparse(RiboCrypt::RiboCrypt_app), collapse = " ")
  expect_true(grepl("rc_no_webgl_notice_script()", app, fixed = TRUE))
})
