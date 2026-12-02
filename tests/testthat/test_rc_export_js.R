test_that("export menu JavaScript finds the graph and builds the download options", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript tests")
  withr::local_envvar(RIBOCRYPT_EXPORT_JS = system.file("js", "rc_export.js", package = "RiboCrypt"))
  result <- suppressWarnings(system2(node, c("--test", shQuote(test_path("js", "rc-export.cjs"))), stdout = TRUE, stderr = TRUE))
  expect_null(attr(result, "status"), info = paste(result, collapse = "\n"))
})
