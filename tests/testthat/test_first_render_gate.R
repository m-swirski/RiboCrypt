# Start-up order (Håkon 2026-12-09): a deep link renders its own tab first; idle work for hidden pages
# (on_first_tab(prewarm = ...)) waits for the client's "first render done" (inst/js/first_render_gate.js).

run_later <- function(n = 20) for (i in seq_len(n)) { later::run_now(0.02); Sys.sleep(0.01) }

test_that("prewarm waits for the landing tab's first render when the session has a gate", {
  starts <- 0L
  server <- function(input, output, session) {
    rc_first_render_gate(input, session)
    on_first_tab(input, "Observatory", function() starts <<- starts + 1L, prewarm = 0)
  }
  shiny::testServer(server, {
    session$setInputs(navbarID = "browser")
    run_later()
    expect_equal(starts, 0L)                                 # Tracks not drawn yet: nothing built
    expect_false(session$userData$rc_first_render_gate$open)
    session$setInputs(rc_first_render = list(ms = 2500, reason = "rendered", tab = "browser"))
    expect_true(session$userData$rc_first_render_gate$open)
    run_later()
    expect_equal(starts, 1L)                                 # built in idle time after the render
    session$setInputs(navbarID = "Observatory")
    expect_equal(starts, 1L)
  })
  # a visit before the render builds the module at once (as without prewarm), the later prewarm does nothing
  starts <- 0L
  shiny::testServer(server, {
    session$setInputs(navbarID = "Observatory")
    expect_equal(starts, 1L)
    session$setInputs(rc_first_render = list(ms = 1, reason = "rendered"))
    run_later()
    expect_equal(starts, 1L)
  })
})

test_that("rc_after_first_render keeps the flush delay and runs registrations made after the gate opened", {
  order <- character()
  server <- function(input, output, session) {
    gate <- rc_first_render_gate(input, session)
    rc_after_first_render(gate, function() order <<- c(order, "a"), delay = 0.3)
    rc_after_first_render(gate, function() order <<- c(order, "b"), delay = 0)
  }
  shiny::testServer(server, {
    session$flushReact()
    session$setInputs(rc_first_render = list(ms = 1))
    run_later(5)
    expect_identical(order, "b")                             # b: gate + yield; a: not before flush + 0.3 s
    run_later(30)
    expect_identical(order, c("b", "a"))
    gate <- session$userData$rc_first_render_gate
    rc_after_first_render(gate, function() order <<- c(order, "c"), delay = 0, session = session)
    session$flushReact()
    run_later(5)
    expect_identical(order, c("b", "a", "c"))
  })
})

test_that("sessions without a gate keep the old prewarm (first flush + delay)", {
  starts <- 0L
  shiny::testServer(function(input, output, session) {
    on_first_tab(input, "Observatory", function() starts <<- starts + 1L, prewarm = 0)
  }, {
    session$setInputs(navbarID = "browser")
    run_later()
    expect_equal(starts, 1L)
  })
})

test_that("first_render_gate.js: settled() waits for idle, visible recalculating outputs and undrawn Plotly outputs", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "node not available")
  js <- system.file("js", "first_render_gate.js", package = "RiboCrypt")
  code <- sprintf("const m=require(%s); const s=m.settled; const o=(x)=>Object.assign({visible:true,recalculating:false,plotly:false,hasValue:true,drawn:true},x);
    const t=[
      [s({busy:false,values:3,outputs:[o({})]}), true],
      [s({busy:true,values:3,outputs:[o({})]}), false],
      [s({busy:false,values:0,outputs:[o({})]}), false],
      [s({busy:false,values:3,outputs:[o({recalculating:true})]}), false],
      [s({busy:false,values:3,outputs:[o({recalculating:true,visible:false})]}), true],
      [s({busy:false,values:3,outputs:[o({plotly:true,drawn:false})]}), false],
      [s({busy:false,values:3,outputs:[o({plotly:true,drawn:false,hasValue:false})]}), true],
      [s({busy:false,values:3,outputs:[o({plotly:true,drawn:true})]}), true]];
    const bad=t.map((x,i)=>x[0]===x[1]?null:i).filter(x=>x!==null); if(bad.length){console.log('bad',bad);process.exit(1);} console.log('ok');",
    deparse(normalizePath(js)))
  out <- system2(node, c("-e", shQuote(code)), stdout = TRUE, stderr = TRUE)
  expect_equal(attr(out, "status") %||% 0L, 0L)
  expect_true(any(out == "ok"))
})

test_that("the app page carries the gate script and the page pre-render is a deferred start-up item", {
  expect_match(as.character(rc_first_render_script()), "rc_first_render", fixed = TRUE)
  items <- rc_prerender_items()
  expect_true("page" %in% items$item)
  expect_identical(items[item == "page"]$when, "deferred")
  expect_error(rc_page_prerender(NULL), class = "rc_init_unavailable")
  app <- cache_static_app_ui(shiny::shinyApp(shiny::fluidPage("x"), function(input, output, session) {}))
  expect_true(isTRUE(rc_page_prerender(app)))
})

test_that("rc_flow_js clickWhenReady counts waiting auto-draw clicks (window.rcPendingClicks) and clicks after two stable idle polls", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "node not available")
  js <- tempfile(fileext = ".js"); writeLines(rc_flow_js(), js)
  code <- sprintf("const fs=require('fs'); let clicks=0, handler=null; const sel={selectize:{getValue:()=>'TX1'}};
    global.window=global; global.document={addEventListener(){}, documentElement:{classList:{contains:()=>false}},
      getElementById:(id)=>id==='tx'?sel:id==='go'?{click(){clicks++;}}:null, querySelectorAll:()=>[]};
    global.Shiny={addCustomMessageHandler:(n,f)=>{handler=f;}};
    eval(fs.readFileSync(%s,'utf8'));
    handler({button:'go',select:'tx'});
    if (window.rcPendingClicks!==1||clicks!==0) { console.log('bad1'); process.exit(1); }
    setTimeout(()=>{ if (clicks!==1||window.rcPendingClicks!==0) { console.log('bad2',clicks,window.rcPendingClicks); process.exit(1); } console.log('ok'); }, 350);",
    deparse(normalizePath(js)))
  out <- system2(node, c("-e", shQuote(code)), stdout = TRUE, stderr = TRUE)
  expect_equal(attr(out, "status") %||% 0L, 0L)
  expect_true(any(out == "ok"))
})

test_that("rc_dev_compile does nothing for an installed package or when switched off", {
  old <- options(RiboCrypt.dev_compile = FALSE); on.exit(options(old), add = TRUE)
  expect_identical(rc_dev_compile(), 0L)
  options(RiboCrypt.dev_compile = TRUE)
  if (!rc_is_dev_load()) expect_identical(rc_dev_compile(), 0L)
  expect_type(rc_is_dev_load(), "logical")
})
