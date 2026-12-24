# Single locus > Heatmap draws only on Update plot (Håkon 2026-12-13): visiting the heatmap drew the default gene (ATF4)
# by itself, and after one draw a selection picked on the Selection page re-read the libraries and redrew the heatmap
# while the user was still in Selection mode (~10 s for a large selection). Now: no draw on arrival, the drawn
# selection is bound to the draw, a Tracks -> Heatmap mode switch only selects the locus; the Fig. 6C preset button
# and heatmap links still draw on click.

human_tx <- c("ENST00000674920", "ENST00000396680")
sel <- function(runs, label = "Sel") rc_subset(list(A = runs), "Homo sapiens", label = label)

# The page's chain (browser_allsamp_server): draw gate -> drawn selection / read runs bound to the draw -> table,
# plus the real arrival server. reads counts how often the libraries would be read.
chain_server <- function(subset, request = shiny::reactive(NULL)) function(input, output, session) {
  df <- shiny::reactive(new("experiment", txdb = "human.db", organism = "Homo sapiens"))
  draw <- megabrowser_draw_gate(input, df, shiny::reactive(stats::setNames(seq_along(human_tx), human_tx)),
                                shiny::reactive("human.db"))
  reads <- shiny::reactiveVal(0L)
  drawn_subset <- shiny::reactive(subset()) |> shiny::bindEvent(draw(), ignoreInit = FALSE, ignoreNULL = TRUE)
  read_runs <- shiny::reactive(megabrowser_read_runs(subset(), paste0("SRR", 1:20))) |>
    shiny::bindEvent(draw(), ignoreInit = FALSE, ignoreNULL = TRUE)
  table_all <- shiny::reactive({
    runs <- read_runs() %||% paste0("SRR", 1:20)
    reads(shiny::isolate(reads()) + 1L)
    list(table = matrix(1, 3, length(runs), dimnames = list(NULL, runs)))
  })
  st <- rc_megabrowser_arrival_server(input, output, session, df, subset, request, table_all, function() table_all(),
                                      tab = "MegaBrowser", drawn_subset = drawn_subset)
  session$userData$reads <- reads
  session$userData$state <- st
}

test_that("visiting the heatmap draws nothing: 'Press Update plot' until the user presses it", {
  live <- shiny::reactiveVal(NULL)
  rc_isolated_test_server(shiny::testServer(chain_server(live), {
    session$setInputs(navbarID = "MegaBrowser", gene = "ATF4-ENSG00000128272", tx = human_tx[1])
    session$elapse(400)                                   # past the arrival debounce
    expect_identical(shiny::isolate(session$userData$state()), "ask")
    expect_equal(shiny::isolate(session$userData$reads()), 0L)
    html <- paste(output$rc_arrival$html)
    expect_match(html, "Press Update plot to draw the heatmap of ATF4", fixed = TRUE)
    expect_false(grepl("Draw heatmap", html, fixed = TRUE))
    session$setInputs(go = 1)                             # Update plot
    expect_identical(shiny::isolate(session$userData$state()), "drawn")
    expect_equal(shiny::isolate(session$userData$reads()), 1L)
  }))
})

test_that("a selection or gene changed after a draw neither reads nor redraws until Update plot", {
  live <- shiny::reactiveVal(sel(paste0("SRR", 1:3), "Small"))
  rc_isolated_test_server(shiny::testServer(chain_server(live), {
    session$setInputs(gene = "ATF4-ENSG00000128272", tx = human_tx[1], go = 1)
    expect_equal(shiny::isolate(session$userData$reads()), 1L)
    expect_match(paste(output$rc_arrival$html), "in 3 libraries (selection: Small)", fixed = TRUE)
    live(sel(paste0("SRR", 1:20), "Massive")); session$flushReact()   # picked on the Selection page
    expect_equal(shiny::isolate(session$userData$reads()), 1L)        # was: read + redraw while in Selection
    html <- paste(output$rc_arrival$html)
    expect_match(html, "in 3 libraries (selection: Small)", fixed = TRUE)   # the line describes the drawn heatmap
    expect_match(html, "press Update plot to redraw", fixed = TRUE)
    session$setInputs(go = 2)
    expect_equal(shiny::isolate(session$userData$reads()), 2L)
    html <- paste(output$rc_arrival$html)
    expect_match(html, "in 20 libraries (selection: Massive)", fixed = TRUE)
    expect_false(grepl("press Update plot to redraw", html, fixed = TRUE))
    session$setInputs(tx = human_tx[2])                               # another isoform: hint, no draw
    expect_equal(shiny::isolate(session$userData$reads()), 2L)
    expect_match(paste(output$rc_arrival$html), "press Update plot to redraw", fixed = TRUE)
  }))
})

test_that("a mode-switch request (draw = FALSE) leaves the arrival waiting for Update plot; a link request draws", {
  mk <- function(draw) {
    r <- rc_view_request("single_locus", NULL, locus = list(id = human_tx[1], gene = "ATF4-ENSG00000128272"), target = "megabrowser")
    if (is.null(draw)) r else structure(r, draw = draw)
  }
  for (case in list(list(r = mk(FALSE), state = "ask"), list(r = mk(NULL), state = "drawing"))) {
    rc_isolated_test_server(shiny::testServer(chain_server(shiny::reactiveVal(NULL), shiny::reactive(case$r)), {
      session$setInputs(navbarID = "MegaBrowser", gene = "ATF4-ENSG00000128272", tx = human_tx[1])
      session$elapse(400)
      expect_identical(shiny::isolate(session$userData$state()), case$state)
      expect_equal(shiny::isolate(session$userData$reads()), 0L)
    }))
  }
})

test_that("Fig. 6C preset click draws immediately (go_to_locus with the default draw = TRUE)", {
  preset <- megabrowser_fig6c_preset()
  calls <- list()
  testthat::local_mocked_bindings(delay = function(ms, expr) force(expr), runjs = function(...) NULL,
                                  toggleClass = function(...) NULL, .package = "shinyjs")
  server <- function(input, output, session) {
    megabrowser_rank_server(input, session,
      df = shiny::reactive(new("experiment", txdb = "human.db", organism = preset$organism)),
      metadata_plus = shiny::reactive(stats::setNames(data.frame(Run = "SRR1", x = 1), c("Run", preset$view$rank_by))),
      controller = shiny::reactive(NULL),
      gene_name_list = shiny::reactive(data.table::data.table(value = preset$tx, label = paste0(preset$gene, "-ENSG00000128272"))),
      id = "browser_allsamp", go_to_locus = function(locus, draw = TRUE) calls[[length(calls) + 1L]] <<- c(locus, draw = draw))
  }
  rc_isolated_test_server(shiny::testServer(server, {
    session$setInputs(fig6c_preset = 1)
    # it plots once the draw-time settings are back from the browser (read-back, no fixed wait): the client's
    # answer to the preset's update messages
    expect_length(calls, 0L)
    do.call(session$setInputs, megabrowser_link_expected(megabrowser_preset_state("fig6c")))
    expect_length(calls, 1L)
    expect_identical(calls[[1]]$tx, preset$tx)
    expect_true(calls[[1]]$draw)
  }))
})

test_that("page wiring: read runs and the drawn selection are bound to the draw; mode switch is select-only", {
  src <- gsub("[[:space:]]", "", paste(deparse(body(browser_allsamp_server)), collapse = ""))
  expect_match(src, "drawn_subset<-reactive(live_subset())%>%bindEvent(draw(),ignoreInit=FALSE,ignoreNULL=TRUE)", fixed = TRUE)
  expect_match(src, "error=function(e)NULL)))%>%bindEvent(draw(),ignoreInit=FALSE,ignoreNULL=TRUE)", fixed = TRUE)  # read_runs
  expect_match(src, "s<-drawn_subset()", fixed = TRUE)                       # active_subset
  expect_match(src, "go_to_locus(locus,draw=FALSE)", fixed = TRUE)
  expect_false(grepl("[^_]subset\\(\\)", gsub("(live|drawn|active)_subset\\(\\)", "", src)))  # no live selection read elsewhere
  arr <- paste(deparse(rc_megabrowser_arrival_server), collapse = " ")
  expect_false(grepl("rc_auto_draw_decision", arr, fixed = TRUE))
  sync <- paste(deparse(rc_locus_mode_sync_server), collapse = " ")
  expect_match(sync, "draw = FALSE", fixed = TRUE)
})
