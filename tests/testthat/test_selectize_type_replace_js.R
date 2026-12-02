test_that("single selectize boxes: typing replaces the value, leaving restores it", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript tests")
  withr::local_envvar(RIBOCRYPT_TYPE_REPLACE_JS = system.file("js", "selectize_type_replace.js", package = "RiboCrypt"))
  result <- suppressWarnings(system2(node, c("--test", shQuote(test_path("js", "selectize-type-replace.cjs"))), stdout = TRUE, stderr = TRUE))
  expect_null(attr(result, "status"), info = paste(result, collapse = "\n"))
})

test_that("the type-replace script is in the app head", {
  tag <- as.character(rc_selectize_type_replace_script())
  expect_match(tag, "_rcTypeReplace", fixed = TRUE)
  expect_match(tag, "addEventListener('keydown'", fixed = TRUE)
})

test_that("early tab script never queries a menu toggle's '#'", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript tests")
  withr::local_envvar(RIBOCRYPT_EARLY_TAB_JS = system.file("js", "early_tab.js", package = "RiboCrypt"))
  result <- suppressWarnings(system2(node, c("--test", shQuote(test_path("js", "early-tab.cjs"))), stdout = TRUE, stderr = TRUE))
  expect_null(attr(result, "status"), info = paste(result, collapse = "\n"))
})

test_that("context bar: the active tab is never a menu toggle, and the bar height pads scrolling", {
  js <- rc_context_bar_js()
  expect_match(js, ".nav-link.active[data-value]:not(.dropdown-toggle)", fixed = TRUE)
  expect_match(js, "!e.target.classList.contains('dropdown-toggle')", fixed = TRUE)
  expect_match(js, "--rc-ctx-h", fixed = TRUE)
  expect_match(js, "ResizeObserver", fixed = TRUE)
  expect_match(as.character(rc_header_styling()), "scroll-padding-top: calc(var(--rc-ctx-h", fixed = TRUE)
})
