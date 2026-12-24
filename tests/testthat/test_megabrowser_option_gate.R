# rc_loadtime 2026-12-24 (a2): View options that are off do not redraw the heatmap; clicks are sent on the leading edge

test_that("rank options key ignores options that are off and sees every option that is on", {
  base <- list(rank_by = "", anchor_fc = FALSE, anchor_clip = 4, rank_stats = FALSE, rank_ratio = "", view_window = "")
  key <- function(...) megabrowser_rank_options_key(megabrowser_rank_options(utils::modifyList(base, list(...))))
  k0 <- key()
  expect_identical(key(anchor_clip = 6), k0)        # fold change off: its clip is not read
  expect_identical(key(rank_stats = TRUE), k0)        # statistics text: read only by the rank sidebar
  expect_false(identical(key(rank_by = "ISR_noATF4", rank_stats = TRUE), key(rank_by = "ISR_noATF4")))
  expect_false(identical(key(axis_title = TRUE), k0))
  expect_false(identical(key(model_top = TRUE), k0))
  expect_false(identical(key(model_top = TRUE, model_regions = "u=1:9"), key(model_top = TRUE)))
  expect_false(identical(key(profile_dark = TRUE), k0))
  expect_false(identical(key(x_origin = "cds"), k0))
  expect_false(identical(key(colorbar_below = TRUE), k0))
  expect_false(identical(key(anchor_fc = TRUE), k0))
  expect_false(identical(key(anchor_fc = TRUE, anchor_clip = 6), key(anchor_fc = TRUE)))
  expect_false(identical(key(view_window = "10:200"), k0))
  expect_false(identical(key(rank_by = "ISR_noATF4"), k0))
  expect_false(identical(key(rank_by = "ISR_noATF4", rank_ratio = "1:10;20:30"), key(rank_by = "ISR_noATF4")))
})

test_that("megabrowser_stable_rank_options() invalidates only when the key changes", {
  shiny::testServer(function(input, output, session) {
    opts <- megabrowser_stable_rank_options(shiny::reactive(megabrowser_rank_options(input)))
    runs <- 0L
    seen <- shiny::reactive({ runs <<- runs + 1L; opts() })
    shiny::observe(seen())
    session$userData$runs <- function() runs
    session$userData$opts <- opts
  }, {
    session$setInputs(anchor_fc = FALSE, anchor_clip = 4, rank_by = "")
    n0 <- session$userData$runs()
    session$setInputs(anchor_clip = 8)           # off: no redraw
    expect_identical(session$userData$runs(), n0)
    session$setInputs(anchor_fc = TRUE)          # on: redraw with the current clip
    expect_identical(session$userData$runs(), n0 + 1L)
    expect_identical(shiny::isolate(session$userData$opts())$clip, 8)
    session$setInputs(anchor_clip = 10)
    expect_identical(shiny::isolate(session$userData$opts())$clip, 10)
  })
})

test_that("the async heatmap request is sent at the click (leading edge), clicks in the window coalesce", {
  src <- paste(deparse(megabrowser_async_table), collapse = "\n")
  expect_match(src, "shiny::throttle(draw, click_ms)", fixed = TRUE)
  expect_no_match(src, "debounce(draw", fixed = TRUE)
})

test_that("browser-side peer sync gives the relayouts of the server sync (sync_megabrowser_x_shiny)", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript callback tests")
  js <- system.file("js", "megabrowser_layout.js", package = "RiboCrypt")
  runner <- tempfile(fileext = ".cjs")
  writeLines(c("const fs = require('fs'); global.window = {addEventListener: () => {}};",
               "global.document = {querySelectorAll: () => [], addEventListener: () => {}}; global.jQuery = () => ({on: () => {}});",
               "eval(fs.readFileSync(process.argv[2], 'utf8'));",
               "const evs = JSON.parse(fs.readFileSync(process.argv[3], 'utf8'));",
               "console.log(JSON.stringify(evs.map(e => window.rcMegaPeerSyncEvent(e.ev, e.data))));"), runner)
  evs <- list(
    list(ev = list("xaxis.range[0]" = 10.5, "xaxis.range[1]" = 200.2), data = list(y_max = 6827, x_reset = c(1, 1500))),
    list(ev = list("xaxis.range" = list(3, 90)), data = list(y_max = 10, x_reset = c(1, 1500))),
    list(ev = list("xaxis.autorange" = TRUE, "yaxis.autorange" = TRUE), data = list(y_max = 6827, x_reset = c(1, 1500))),
    list(ev = list("xaxis.autorange" = TRUE), data = list(y_max = NULL, x_reset = NULL)),
    list(ev = list("yaxis.range[0]" = 10, "yaxis.range[1]" = 300), data = list(y_max = 6827, x_reset = c(1, 1500))),
    list(ev = list("yaxis.autorange" = TRUE), data = list(y_max = NULL, x_reset = c(1, 15))),
    list(ev = list("xaxis2.range[0]" = 5, "xaxis2.range[1]" = 50, "yaxis2.range" = list(1, 4)), data = list(y_max = 16, x_reset = c(1, 1500))),
    list(ev = list(width = 900), data = list(y_max = 16, x_reset = c(1, 1500))))
  f <- tempfile(fileext = ".json")
  writeLines(as.character(htmlwidgets:::toJSON(evs)), f)   # the onRender data path of megabrowser_add_peer_sync()
  out <- suppressWarnings(system2(node, c(shQuote(runner), shQuote(js), shQuote(f)), stdout = TRUE, stderr = TRUE))
  expect_null(attr(out, "status"), info = paste(out, collapse = "\n"))
  got <- jsonlite::fromJSON(paste(out, collapse = ""), simplifyVector = FALSE)
  norm <- function(z) jsonlite::fromJSON(as.character(shiny:::toJSON(z)), simplifyVector = FALSE)  # plotlyProxy payload
  for (i in seq_along(evs)) {
    e <- evs[[i]]
    x <- mb_x_relayout_from_event(mb_read_axis_event(e$ev, c("xaxis", "xaxis2", "xaxis3")), e$data$x_reset)
    y <- mb_y_relayout_from_event(mb_read_axis_event(e$ev, c("yaxis", "yaxis2", "yaxis3")), e$data$y_max, TRUE)
    want <- norm(list(x = if (length(x)) x else NULL, y = y))
    expect_identical(got[[i]]$x, want$x, info = paste("event", i))
    expect_identical(got[[i]]$y, want$y, info = paste("event", i))
  }
})

test_that("with the browser-side sync the heatmap sends no relayout event and carries the sync data", {
  p <- plotly::plot_ly(x = 1:3, y = 1:3, type = "scatter", mode = "markers")
  withr::local_options(RiboCrypt.megabrowser_client_sync = TRUE)
  mid <- mb_mid_plot_shiny(p)
  expect_false("plotly_relayout" %in% unlist(mid$x$shinyEvents))
  synced <- megabrowser_add_peer_sync(mid, 12, c(1, 300), c("a-mb_top_summary", "a-mb_bottom_gene"), "a-d")
  hook <- synced$jsHooks$render[[length(synced$jsHooks$render)]]
  expect_match(hook$code, "rcMegaPeerSync", fixed = TRUE)
  expect_identical(hook$data$x_reset, c(1, 300))
  withr::local_options(RiboCrypt.megabrowser_client_sync = FALSE)
  expect_true("plotly_relayout" %in% unlist(mb_mid_plot_shiny(p)$x$shinyEvents))
  expect_identical(megabrowser_add_peer_sync(mid, 12, c(1, 300), "x", "d"), mid)
})
