# Megabrowser heatmap payload (speed, 2026-12-01): rows binned to the screen, base64 float32 matrices.

payload_table <- function(libraries = 12L, positions = 5L, clusters = c(7L, 5L)) {
  set.seed(1)
  m <- matrix(runif(positions * libraries), positions, libraries,
              dimnames = list(NULL, paste0("SRR", seq_len(libraries))))
  attr(m, "km") <- list(cluster = rep(seq_along(clusters), clusters))
  attr(m, "row_order_list") <- split(seq_len(libraries), rep(seq_along(clusters), clusters))
  m
}

test_that("values, rows and plot are unchanged when rows fit the screen", {
  m <- payload_table()
  d <- megabrowser_plotly_heatmap_data(m, max_rows = 12L)
  expect_false(d$rows_binned)
  expect_identical(d$z, t(m)[unlist(attr(m, "row_order_list")), ])
  expect_identical(d$y, 1:12)
  expect_equal(d$zlim, range(m))
  p <- plotly::plotly_build(megabrowser_plotly_heatmap(m, c("white", "blue")))
  tr <- p$x$data[[1]]
  expect_identical(as.vector(tr$z), as.vector(d$z))
  expect_identical(dim(tr$z), dim(d$z))
  expect_equal(c(tr$y0, tr$dy), c(1, 1))
  expect_null(tr$y)
  expect_equal(c(tr$zmin, tr$zmax), range(m))
  expect_false(tr$meta$rc_mega_binned)
})

test_that("rows above the cap are averaged within clusters, keeping row coordinates", {
  m <- payload_table()
  d <- megabrowser_plotly_heatmap_data(m, max_rows = 4L)
  expect_true(d$rows_binned)
  full <- t(m)[unlist(attr(m, "row_order_list")), ]
  # cluster 1 (7 rows) -> 2 bins, cluster 2 (5 rows) -> 1 bin; no bin spans two clusters
  bins <- libmatrix_row_bins(factor(rep(1:2, c(7, 5))), 4L)
  expect_equal(max(bins[1:7]) < min(bins[8:12]), TRUE)
  expect_equal(nrow(d$z), max(bins))
  expect_equal(unname(d$z[1, ]), colMeans(full[bins == 1, ]))
  expect_equal(d$y, as.numeric(tapply(1:12, bins, mean)))
  expect_equal(d$y_range, c(0.5, 12.5))
  expect_equal(d$n_rows, 12L)
  # colour limits of the full matrix, not of the averaged one
  expect_equal(d$zlim, range(full))
  # a click on a bin (y = mean row index) resolves to a library of that bin
  run <- megabrowser_clicked_library(list(y = d$y[1]), m)
  expect_true(run %in% colnames(m)[unlist(attr(m, "row_order_list"))[bins == 1]])
  tr <- plotly::plotly_build(megabrowser_plotly_heatmap(m, c("white", "blue"), max_rows = 4L))$x$data[[1]]
  expect_equal(as.vector(tr$y), d$y)
  expect_null(tr$y0)
  expect_true(tr$meta$rc_mega_binned)
  expect_equal(tr$meta$rc_mega_rows, 12L)
})

test_that("frame view bins the encoded colours and the hover values together", {
  m <- payload_table(libraries = 9L, positions = 6L, clusters = 9L)
  attr(m, "split_by_frame") <- TRUE
  d <- megabrowser_plotly_heatmap_data(m, max_rows = 3L)
  expect_equal(dim(d$z), c(3L, 6L))
  expect_equal(dim(d$customdata), c(3L, 6L))
  # each column keeps its frame band (integer part = phase 0, 1, 2)
  expect_equal(floor(d$z[1, ]), rep(0:2, 2))
})

test_that("matrices travel as base64 float32 that decodes to the same values", {
  m <- matrix(c(0.5, NA, 1/3, 2, 0, -1.25), 2, 3)
  js <- megabrowser_matrix_js(m)
  expect_s3_class(js, "JS_EVAL")
  b64 <- sub("^window\\.rcMegaDecode\\('([^']*)',2,3\\)$", "\\1", js)
  values <- readBin(jsonlite::base64_dec(b64), "double", n = 6L, size = 4L, endian = "little")
  expect_equal(values, as.vector(t(m)), tolerance = 1e-7)
  expect_true(is.na(values[4]))
})

test_that("widget JSON registers the matrices as evals and keeps the rest as plotly JSON", {
  m <- payload_table()
  p <- plotly::plotly_build(megabrowser_plotly_heatmap(m, c("white", "blue")))
  expect_identical(attr(p$x, "TOJSON_FUNC"), megabrowser_widget_json)
  json <- htmlwidgets:::toJSON(htmlwidgets:::createPayload(p))
  parsed <- jsonlite::fromJSON(json, simplifyVector = FALSE)
  expect_identical(unlist(parsed$evals), "data.0.z")
  expect_match(parsed$x$data[[1]]$z, "^window\\.rcMegaDecode\\('")
  expect_identical(parsed$x$data[[1]]$type, "heatmap")
  expect_equal(unlist(parsed$x$layout$yaxis$range), c(0.5, 12.5))
  expect_false(any(c("attrs", "visdat", "cur_data") %in% names(parsed$x)))
})

test_that("the browser decoder of megabrowser_layout.js rebuilds the matrix", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "node not available")
  m <- matrix(c(0.5, NA, 1/3, 2, 0, -1.25), 2, 3)
  script <- tempfile(fileext = ".js")
  on.exit(unlink(script))
  layout <- system.file("js", "megabrowser_layout.js", package = "RiboCrypt")
  writeLines(c("global.window = {addEventListener: () => {}};",
               "global.document = {addEventListener: () => {}};",
               "global.jQuery = () => ({on: () => {}});",
               sprintf("require(%s);", encodeString(layout, quote = "'")),
               # rows are Float32Array views; a missing cell stays NaN (plotly cleans NaN and null alike)
               paste0("console.log(JSON.stringify(Array.from(", megabrowser_matrix_js(m),
                      ", r => Array.from(r, v => v === v ? v : 'NaN'))));")), script)
  out <- jsonlite::fromJSON(system2(node, script, stdout = TRUE), simplifyVector = FALSE)
  expect_length(out, 2L)
  expect_identical(out[[2]][[1]], "NaN")
  expect_equal(unlist(out[[1]]), c(0.5, 1/3, 0), tolerance = 1e-7)
  expect_equal(out[[2]][[3]], -1.25)
})

test_that("a zoom returns the visible rows at full resolution", {
  m <- payload_table(libraries = 30L, clusters = c(20L, 10L))
  full <- megabrowser_plotly_heatmap_data(m, max_rows = Inf)
  rows <- megabrowser_zoom_rows(m, list(y0 = 4.6, y1 = 9.2), max_rows = 10L)
  expect_equal(rows$y, 4:10)
  expect_equal(c(rows$rows, rows$cols), c(7L, 5L))
  z <- readBin(jsonlite::base64_dec(rows$z), "double", n = 35L, size = 4L, endian = "little")
  expect_equal(z, as.vector(t(full$z[4:10, ])), tolerance = 1e-7)
  expect_null(rows$customdata)
  # a wide range is binned again, within clusters
  wide <- megabrowser_zoom_rows(m, list(y0 = 0, y1 = 31), max_rows = 4L)
  expect_lte(wide$rows, 5L)
  expect_equal(wide$y[1] < 20.5, TRUE)
  expect_null(megabrowser_zoom_rows(m, list(y0 = "a", y1 = 2)))
  expect_null(megabrowser_zoom_rows(m, list(y0 = 40, y1 = 50)))
})

test_that("the zoom server answers input$mb_zoom_rows with an rc-mega-rows message", {
  m <- payload_table()
  sent <- list()
  shiny::testServer(function(id) shiny::moduleServer(id, function(input, output, session) {
    messenger <- list(ns = session$ns, sendCustomMessage = function(type, message)
      sent[[length(sent) + 1L]] <<- list(type = type, message = message))
    megabrowser_zoom_server(input, messenger, shiny::reactive(list(table = m)))
  }), args = list(id = "mb"), {
    session$setInputs(color_mult = 3, mb_zoom_rows = list(y0 = 2, y1 = 5))
  })
  expect_length(sent, 1L)
  expect_identical(sent[[1]]$type, "rc-mega-rows")
  expect_identical(sent[[1]]$message$id, "mb-myPlotlyPlot")
  expect_equal(sent[[1]]$message$y, 2:5)
})

test_that("base64 matrix payload is one line (a JS string literal must not contain newlines)", {
  m <- matrix(runif(400), 20, 20)
  b <- megabrowser_matrix_base64(m)
  expect_false(grepl("\n", b, fixed = TRUE))
  back <- readBin(jsonlite::base64_dec(b), "double", n = length(m), size = 4L, endian = "little")
  expect_equal(back, as.vector(t(m)), tolerance = 1e-6)
})
