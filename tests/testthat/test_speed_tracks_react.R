# Speed round 4: Tracks redraws with Plotly.react when the figure structure is unchanged (browser_plotly_react.js)

test_that("structure signature / purge substitute (JS)", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript tests")
  withr::local_envvar(RIBOCRYPT_TRACKS_REACT_JS = system.file("js", "browser_plotly_react.js", package = "RiboCrypt"))
  result <- suppressWarnings(system2(node, c("--test", shQuote(test_path("js", "browser-plotly-react.cjs"))), stdout = TRUE, stderr = TRUE))
  expect_null(attr(result, "status"), info = paste(result, collapse = "\n"))
})

test_that("the Tracks plot output carries the react class and the script; the option turns it off", {
  html <- as.character(RiboCrypt:::rc_tracks_plot_output("browser-c", "600px"))
  expect_match(html, '<div id="browser-c"[^>]*class="[^"]*rc-plotly-react-tracks')  # on the widget div itself
  expect_match(html, "__rcTracksReact", fixed = TRUE)
  expect_match(html, 'id="browser-c"', fixed = TRUE)
  withr::local_options(RiboCrypt.tracks_plotly_react = FALSE)
  html <- as.character(RiboCrypt:::rc_tracks_plot_output("browser-c", "600px"))
  expect_false(grepl("rc-plotly-react-tracks", html, fixed = TRUE))
})

test_that("the Tracks UI uses the react output for the main plot", {
  src <- paste(deparse(RiboCrypt:::browser_ui_shared), collapse = "\n")
  expect_match(src, "rc_tracks_plot_output(ns(main_plot_output_id)", fixed = TRUE)
})


test_that("Tracks predraw: one draw in the dynamic / local y state, equal to draw + restyle + relayout (JS)", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript tests")
  withr::local_envvar(RIBOCRYPT_JS_DIR = dirname(system.file("js", "browser_plotly_react.js", package = "RiboCrypt")))
  result <- suppressWarnings(system2(node, c("--test", shQuote(test_path("js", "browser-predraw.cjs"))), stdout = TRUE, stderr = TRUE))
  expect_null(attr(result, "status"), info = paste(result, collapse = "\n"))
})

test_that("the dynamic display and local y hooks carry the predraw marker; the option turns it off", {
  expect_true(RiboCrypt:::browser_tracks_predraw())
  p <- RiboCrypt:::browser_local_y_zoom(plotly::plot_ly(), NULL, "columns", "id", c(1, 10))
  expect_identical(tail(p$jsHooks$render, 1)[[1]]$data$rc_predraw, "react")  # local y: Plotly.react draws only
  withr::local_options(RiboCrypt.tracks_predraw = FALSE)
  expect_false(RiboCrypt:::browser_tracks_predraw())
  p <- RiboCrypt:::browser_local_y_zoom(plotly::plot_ly(), NULL, "columns", "id", c(1, 10))
  expect_false(tail(p$jsHooks$render, 1)[[1]]$data$rc_predraw)
})
