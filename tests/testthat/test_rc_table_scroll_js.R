test_that("table scroll script: popup placement and header / body sync", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript callback tests")
  withr::local_envvar(RIBOCRYPT_TABLE_SCROLL_JS = system.file("js", "rc_table_scroll.js", package = "RiboCrypt"))
  result <- suppressWarnings(system2(node, c("--test", shQuote(test_path("js", "rc-table-scroll.cjs"))),
    stdout = TRUE, stderr = TRUE))
  expect_null(attr(result, "status"), info = paste(result, collapse = "\n"))
})

test_that("the page head carries the scroll script and the table CSS rules it relies on", {
  expect_match(as.character(rc_table_scroll_script()), "rcTableScroll", fixed = TRUE)
  expect_match(paste(deparse(body(RiboCrypt_app)), collapse = "\n"), "rc_table_scroll_script()", fixed = TRUE)
  css <- as.character(rc_table_css())
  expect_match(css, "dataTables_scrollHead[^{}]*\\{ overflow: hidden !important; \\}")
  expect_match(css, "dataTables_sizing \\* \\{ visibility: hidden !important; \\}") # copy of an open popup
  expect_match(css, "dataTables_scrollBody \\{ overflow: auto !important; \\}")
})

test_that("pinned columns are opaque in every row state", {
  css <- as.character(rc_table_css())
  rule <- regmatches(css, regexpr("[^{}]*dtfc-fixed-left[^{}]*\\{[^}]*\\}", css))
  expect_length(rule, 1L)
  expect_match(rule, "background-color: #fff !important", fixed = TRUE)
  for (state in c("tbody tr >", "tr:hover >", "tr.selected >", "tr.selected:hover >"))
    expect_match(rule, paste(state, ".dtfc-fixed-left"), fixed = TRUE)
})
