# Page scrolling (Håkon 2026-12-01: "scroll no longer works?"). Real-browser check:
# tests/manual/scroll.cjs (wheel / touch scroll on every main page, desktop + Android).
# Here: the static parts that decide scroll behaviour.

test_that("no plot turns mouse-wheel zoom on (the wheel scrolls the page, as on master)", {
  # plotly's default scrollZoom for cartesian plots is off; the app must not switch it on anywhere.
  # Find the package R sources (load_all: inst/../R; installed packages have none).
  r_dir <- testthat::test_path("..", "..", "R")
  skip_if_not(dir.exists(r_dir), "package sources not available")
  src <- unlist(lapply(list.files(r_dir, "\\.R$", full.names = TRUE), readLines, warn = FALSE))
  expect_false(any(grepl("scrollZoom\\s*=\\s*(TRUE|T\\b|\"|')", src)))
  js_dir <- testthat::test_path("..", "..", "inst", "js")
  js <- unlist(lapply(list.files(js_dir, "\\.js$", full.names = TRUE), readLines, warn = FALSE))
  expect_false(any(grepl("scrollZoom\\s*:\\s*(true|['\"])", js)))
  # no script cancels wheel / touch scrolling of the page
  expect_false(any(grepl("addEventListener\\(['\"](wheel|mousewheel|touchmove)", js)))
})

test_that("megabrowser static subplot keeps scrollZoom off", {
  p <- plotly::plot_ly(x = 1:3, y = 1:3, type = "scatter", mode = "lines")
  s <- mb_static_subplot_shiny(p, p, p)
  expect_identical(s$x$config$scrollZoom, FALSE)
})

test_that("wide subset tables scroll inside their own box, not the page", {
  html <- as.character(rc_scroll_x(shiny::tableOutput("x")))
  expect_match(html, "overflow-x:auto", fixed = TRUE)
  expect_match(html, "max-width:100%", fixed = TRUE)
  ui <- as.character(rc_subset_builder_ui("sb"))
  expect_match(ui, "rc-scroll-x", fixed = TRUE)
})

test_that("DataTables page lists wrap (a long pagination row widened the phone page)", {
  expect_match(as.character(rc_header_styling()), ".dataTables_wrapper .pagination { flex-wrap: wrap; }", fixed = TRUE)
})
