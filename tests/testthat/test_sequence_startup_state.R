test_that("sequence startup state: axis style and centred placeholder match what render_on_zoom.js would add", {
  p <- plotly::plot_ly(x = c(1, 1000), y = c(1, 2), type = "scatter", mode = "lines") |>
    plotly::layout(xaxis = list(range = c(1, 1000), autorange = FALSE))
  p <- plotly::plotly_build(p)
  n <- length(p$x$data)
  out <- RiboCrypt:::rc_sequence_startup_state(p, nplots = 1L, distance = 100)
  expect_identical(out$x$layout$xaxis$ticks, "outside")
  expect_false(out$x$layout$xaxis$zeroline)
  expect_length(out$x$data, n + 1L)
  ph <- out$x$data[[n + 1L]]
  expect_identical(ph$name, "sequence_placeholder")
  expect_equal(unlist(ph$x), 500.5)          # (floor(1) + ceiling(1000)) / 2, as the script computes
  expect_identical(ph$yaxis, "y2")
  expect_identical(jsonlite::toJSON(ph$x), jsonlite::toJSON(list(500.5)))
  # narrow initial view: the script shows letters, no placeholder; axis style still pre-set
  narrow <- plotly::plotly_build(plotly::layout(p, xaxis = list(range = c(100, 150), autorange = FALSE)))
  out2 <- RiboCrypt:::rc_sequence_startup_state(narrow, 1L, 100)
  expect_length(out2$x$data, n)
  expect_identical(out2$x$layout$xaxis$ticks, "outside")
  # autorange or an unbuilt plot: untouched
  expect_identical(RiboCrypt:::rc_sequence_startup_state(plotly::plot_ly(x = 1, y = 1), 1L, 100)$x$layout$xaxis$ticks, NULL)
})
