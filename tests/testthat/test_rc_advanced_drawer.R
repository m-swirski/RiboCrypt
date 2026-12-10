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

test_that("rc_advanced.js: check() opens the drawer of a non-default input, parses each drawer once, follows re-rendered drawers", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "node not available")
  js <- system.file("js", "rc_advanced.js", package = "RiboCrypt")
  code <- sprintf("let parses=0; const mk=(defs)=>({tagName:'DETAILS',open:false,isConnected:true,getAttribute:()=>{parses++;return JSON.stringify(defs);}});
    const a=mk({x:'2d'}), b=mk({y:'5'}); let list=[a,b];
    global.window={}; global.document={querySelectorAll:()=>list};
    const m=require(%s);
    for (let i=0;i<200;i++) m.check('x','2d');           // default value: stays closed
    m.check('zz','1');                                    // input without a drawer
    if (a.open||b.open||parses!==2) { console.log('bad1',a.open,b.open,parses); process.exit(1); }
    m.check('x','3d'); if (!a.open||b.open) { console.log('bad2'); process.exit(1); }
    const b2=mk({y:'5'}); b.isConnected=false; list=[a,b2];  // b re-rendered
    m.check('y','7'); if (!b2.open) { console.log('bad3'); process.exit(1); }
    console.log('ok');", deparse(normalizePath(js)))
  out <- system2(node, c("-e", shQuote(code)), stdout = TRUE, stderr = TRUE)
  expect_equal(attr(out, "status") %||% 0L, 0L)
  expect_true(any(out == "ok"))
})
