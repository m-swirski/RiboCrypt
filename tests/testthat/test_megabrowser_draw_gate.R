# Single locus > Heatmap (Håkon 2026-12-09):
# 1) a species change while the heatmap auto-draws crashed with "Empty transcript isoform given!" (controller_init):
#    "go" was pressed while the gene list of the new species was being refilled. The draw is now gated on an isoform of
#    the open collection's annotation and the press is replayed once it resolves (megabrowser_draw_gate()).
# 2) zooming the heatmap moved it up and down: every zoom / relayout made the server busy, and the "Reading N
#    libraries" note above the heatmap (shown on html.shiny-busy) appeared and disappeared. The note now follows
#    draws only (.rc-when-drawing), and the peer tracks send no relayout / hover events.

human_tx <- c("ENST00000674920", "ENST00000396680")
mouse_tx <- c("ENSMUST00000109605", "ENSMUST00000109606")

test_that("megabrowser_locus_ready needs an isoform of the open collection's current annotation", {
  expect_true(megabrowser_locus_ready("ENST00000674920", human_tx, "human.db", "human.db"))
  expect_false(megabrowser_locus_ready("", human_tx, "human.db", "human.db"))            # select being refilled
  expect_false(megabrowser_locus_ready(NULL, human_tx, "human.db", "human.db"))
  expect_false(megabrowser_locus_ready(NA_character_, human_tx, "human.db", "human.db"))
  expect_false(megabrowser_locus_ready("ENST00000674920", mouse_tx, "mouse.db", "mouse.db"))  # old species' isoform
  # collection already mouse, annotation still the human one: not ready even though the isoform is in it
  expect_false(megabrowser_locus_ready("ENST00000674920", human_tx, "human.db", "mouse.db"))
  expect_true(megabrowser_locus_ready("ENSMUST00000109605", mouse_tx, "mouse.db", "mouse.db"))
})

gate_module <- function(id, df, tx, txdb) shiny::moduleServer(id, function(input, output, session) {
  draw <- megabrowser_draw_gate(input, df, tx, txdb)
  draws <- shiny::reactiveVal(0L)
  # stands in for the cached controller: count how often it would run and with which isoform
  controller <- shiny::reactive({ draws(shiny::isolate(draws()) + 1L); shiny::isolate(input$tx) }) |>
    shiny::bindEvent(draw(), ignoreInit = FALSE, ignoreNULL = TRUE)
  shiny::observe(controller())
  session$userData$draws <- draws
  session$userData$controller <- controller
})

test_that("species change: a draw pressed before the new isoform resolves waits and then draws once", {
  exp_of <- function(db) new("experiment", txdb = db)
  df <- shiny::reactiveVal(exp_of("human.db"))
  txdb <- shiny::reactiveVal("human.db")
  annotation <- shiny::reactiveVal(stats::setNames(seq_along(human_tx), human_tx))
  tx <- shiny::reactive(annotation())
  rc_isolated_test_server(shiny::testServer(gate_module, args = list(df = df, tx = tx, txdb = txdb), {
    draws <- session$userData$draws
    session$flushReact()                                           # page start (go not pressed yet)
    session$setInputs(tx = "ENST00000674920", go = 1)
    expect_equal(shiny::isolate(draws()), 1L)                      # normal draw
    # species change: collection mouse, the observers have not updated rv / tx / the isoform yet
    df(exp_of("mouse.db")); session$flushReact()
    session$setInputs(go = 2)                                      # the auto-draw press arrives now
    expect_equal(shiny::isolate(draws()), 1L)                      # no draw with the old isoform (was: crash)
    session$setInputs(tx = "")                                     # isoform select emptied while refilling
    expect_equal(shiny::isolate(draws()), 1L)
    txdb("mouse.db"); session$flushReact()                         # rv$curval follows the collection
    expect_equal(shiny::isolate(draws()), 1L)                      # annotation still human
    annotation(stats::setNames(seq_along(mouse_tx), mouse_tx)); session$flushReact()
    expect_equal(shiny::isolate(draws()), 1L)                      # isoform still empty
    session$setInputs(tx = "ENSMUST00000109605")                   # canonical isoform of the new species
    expect_equal(shiny::isolate(draws()), 2L)                      # the kept press is replayed once
    expect_equal(shiny::isolate(session$userData$controller()), "ENSMUST00000109605")
    session$setInputs(tx = "ENSMUST00000109606")                   # isoform change alone does not draw
    expect_equal(shiny::isolate(draws()), 2L)
    session$setInputs(go = 3)
    expect_equal(shiny::isolate(draws()), 3L)
  }))
})

test_that("an empty isoform never reaches the controller (no error cached by bindCache)", {
  df <- shiny::reactiveVal(new("experiment", txdb = "human.db"))
  tx <- shiny::reactive(stats::setNames(seq_along(human_tx), human_tx))
  rc_isolated_test_server(shiny::testServer(gate_module, args = list(df = df, tx = tx, txdb = shiny::reactive("human.db")), {
    session$flushReact()
    session$setInputs(tx = "", go = 1)
    expect_equal(shiny::isolate(session$userData$draws()), 0L)
    session$setInputs(tx = "ENST00000396680")
    expect_equal(shiny::isolate(session$userData$draws()), 1L)
  }))
})

test_that("a press made before the module started is not lost, go = 0 never draws", {
  df <- shiny::reactiveVal(new("experiment", txdb = "human.db"))
  tx <- shiny::reactive(stats::setNames(seq_along(human_tx), human_tx))
  rc_isolated_test_server(shiny::testServer(gate_module, args = list(df = df, tx = tx, txdb = shiny::reactive("human.db")), {
    session$setInputs(tx = "ENST00000674920", go = 1)  # first flush of the module sees go = 1 (click before start)
    expect_equal(shiny::isolate(session$userData$draws()), 1L)
  }))
  rc_isolated_test_server(shiny::testServer(gate_module, args = list(df = df, tx = tx, txdb = shiny::reactive("human.db")), {
    session$setInputs(tx = "ENST00000674920", go = 0)
    expect_equal(shiny::isolate(session$userData$draws()), 0L)
  }))
})

test_that("the megabrowser controller is bound to the gate, not to input$go", {
  src <- gsub("[[:space:]]", "", paste(deparse(body(browser_allsamp_server)), collapse = ""))
  expect_match(src, "megabrowser_draw_gate(input,df,tx", fixed = TRUE)
  expect_match(src, "bindEvent(draw(),ignoreInit=FALSE,ignoreNULL=TRUE)", fixed = TRUE)
  expect_false(grepl("bindEvent(input$go,ignoreInit=TRUE,ignoreNULL=FALSE)", src, fixed = TRUE))
})

test_that("zoom: the heatmap's loading note follows draws, not every busy moment", {
  css <- htmltools::renderTags(rc_states_css())$head
  expect_match(css, "html.shiny-busy.rc-drawing .rc-when-drawing { display:block; }", fixed = TRUE)
  expect_match(css, "rc-drawing", fixed = TRUE)
  src <- paste(deparse(rc_megabrowser_arrival_server), collapse = "\n")
  expect_match(src, "rc-when-drawing", fixed = TRUE)
  expect_false(grepl("rc-when-busy", src, fixed = TRUE))
  js <- rc_drawing_js()
  expect_match(js, "-go", fixed = TRUE)
  expect_match(js, "[data-rc-draw]", fixed = TRUE)
  expect_match(js, "shiny:idle", fixed = TRUE)
})

test_that("zoom: peer tracks send no relayout or hover events (no extra server round trips per zoom)", {
  p <- mb_peer_plot_events(plotly::plot_ly(x = 1:3, y = 1:3, type = "scatter", mode = "lines", source = "mb_top"))
  ev <- plotly::plotly_build(p)$x$shinyEvents
  expect_false("plotly_relayout" %in% ev)
  expect_false("plotly_hover" %in% ev)
  expect_true("plotly_click" %in% ev)
  src <- paste(deparse(body(browser_allsamp_server)), collapse = "\n")
  expect_equal(lengths(regmatches(src, gregexpr("mb_peer_plot_events(", src, fixed = TRUE))), 4L)  # top, bottom, 2 sidebars
})
