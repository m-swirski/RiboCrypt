# rc_plotly_build_once / rc_plotly_finished (speed_plotly_payload.R): one build per plot, same figure
built_plot <- function() {
  p <- plotly::plot_ly(x = 1:5, y = c(2, 4, 1, 3, 5), type = "scatter", mode = "lines", text = letters[1:5])
  plotly::plotly_build(p)
}

test_that("a pending layout() on a built plot is merged as plotly_build() does", {
  p <- built_plot() %>%
    plotly::layout(yaxis = list(autorange = FALSE, range = c(0, 6)), xaxis = list(title = list(text = "nt"))) %>%
    plotly::layout(yaxis = list(fixedrange = TRUE), legend = list(orientation = "h"),
                   annotations = list(list(text = "a", x = 1, y = 1)))
  expect_true(RiboCrypt:::rc_plotly_is_built(p))
  full <- suppressWarnings(plotly::plotly_build(p))
  once <- RiboCrypt:::rc_plotly_build_once(p)
  expect_null(once$x$layoutAttrs)
  expect_identical(once$x$layout, full$x$layout)
  expect_identical(once$x$data, full$x$data)
})

test_that("vectorised annotations are transposed like plotly_build()", {
  p <- built_plot() %>% plotly::layout(annotations = list(text = c("a", "b"), x = c(1, 2), y = 1, showarrow = FALSE))
  full <- suppressWarnings(plotly::plotly_build(p))
  expect_identical(RiboCrypt:::rc_plotly_build_once(p)$x$layout$annotations, full$x$layout$annotations)
})

test_that("unbuilt plots get the full build", {
  p <- plotly::plot_ly(x = 1:3, y = 1:3, type = "scatter", mode = "markers")
  expect_false(RiboCrypt:::rc_plotly_is_built(p))
  expect_identical(RiboCrypt:::rc_plotly_build_once(p)$x$data, plotly::plotly_build(p)$x$data)
})

test_that("a finished plot is not built again, but later changes still are", {
  f <- RiboCrypt:::rc_plotly_finished(built_plot() %>% plotly::layout(yaxis = list(range = c(0, 6))))
  expect_s3_class(f, "rc_plotly_finished")
  expect_identical(plotly::plotly_build(f), f)
  g <- plotly::layout(f, xaxis = list(range = c(1, 3)))
  gb <- plotly::plotly_build(g)
  expect_identical(gb$x$layout$xaxis$range, c(1, 3))
  expect_null(gb$x$layoutAttrs)
  h <- plotly::plotly_build(plotly::add_trace(f, x = 1:2, y = 1:2, type = "scatter", mode = "markers", inherit = FALSE))
  expect_length(h$x$data, 2L)
})

test_that("renderPlotly payload of a finished plot equals the default one without build state", {
  p <- built_plot() %>% plotly::layout(legend = list(orientation = "h"))
  payload <- function(q) {
    j <- htmlwidgets:::toJSON(htmlwidgets:::createPayload(plotly:::prepareWidget(q)))
    j <- jsonlite::fromJSON(j, simplifyVector = FALSE); j$x[c("attrs", "visdat", "cur_data")] <- NULL; j
  }
  expect_identical(payload(RiboCrypt:::rc_plotly_slim(RiboCrypt:::rc_plotly_finished(p))), payload(p))
})
