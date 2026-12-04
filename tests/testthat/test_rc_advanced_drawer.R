# Progressive disclosure (design 2026-12-04): power-user inputs move into closed drawers without changing
# their ids or defaults.

test_that("rc_advanced_drawer is closed by default, keeps its inputs and records their defaults", {
  d <- RiboCrypt:::rc_advanced_drawer(shiny::selectInput("a", "A", c("2d", "3d"), "2d"),
                                      defaults = list(a = "2d", b = 5), label = "Advanced")
  html <- as.character(d)
  expect_match(html, "<details class=\"rc-advanced\"", fixed = TRUE)
  expect_false(grepl("<details[^>]* open", html))
  expect_match(html, "id=\"a\"", fixed = TRUE)
  defs <- jsonlite::fromJSON(htmltools::tagGetAttribute(d, "data-rc-defaults"))
  expect_equal(defs, list(a = "2d", b = "5"))
  expect_match(as.character(RiboCrypt:::rc_advanced_drawer(open = TRUE)), "<details class=\"rc-advanced\" open", fixed = TRUE)
  js <- system.file("js", "rc_advanced.js", package = "RiboCrypt")
  expect_true(file.exists(js) && file.exists(sub("js$", "css", js)))
})

test_that("Select page: UMAP dimensions and grouping options sit in closed drawers with unchanged defaults", {
  ui <- as.character(RiboCrypt:::rc_selection_panel_ui("sb", shiny::div()))
  expect_match(ui, "rc-selection-advanced", fixed = TRUE)
  expect_match(ui, "id=\"sb-classes\"", fixed = TRUE)
  expect_match(ui, "<option value=\"raw\" selected>", fixed = TRUE)
  expect_match(ui, "<input id=\"sb-min_libs\" type=\"number\"[^>]* value=\"5\"")
  src <- paste(deparse(RiboCrypt:::observatory_selector_ui), collapse = "\n")
  expect_match(src, "rc_advanced_drawer", fixed = TRUE)
  expect_match(src, "selected = \"2d\"", fixed = TRUE)
})

test_that("rc_advanced.js: non-default detection", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "node not available")
  js <- system.file("js", "rc_advanced.js", package = "RiboCrypt")
  code <- sprintf("global.window={};global.document={};const m=require(%s);
    const ok=!m.differs('2d','2d')&&m.differs('3d','2d')&&!m.differs(5,'5')&&m.differs('7','5')&&!m.differs(null,'2d')&&!m.differs(['raw'],'raw');
    if(!ok) process.exit(1); console.log('ok');", deparse(normalizePath(js)))
  out <- system2(node, c("-e", shQuote(code)), stdout = TRUE, stderr = TRUE)
  expect_equal(attr(out, "status") %||% 0L, 0L)
  expect_true(any(out == "ok"))
})
