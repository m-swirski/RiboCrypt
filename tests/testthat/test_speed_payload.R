# App v2 phase 3 speed budget: binary matrices over HTTP, slim plotly payloads, Ortholog readiness.

test_that("a matrix reference serves the same float32 bytes over the blob route", {
  set.seed(2)
  m <- matrix(c(runif(11), NA), 3, 4)
  ref <- rc_matrix_ref(m)
  expect_match(ref$url, "^rc-blob/[a-z0-9]{8,64}$")
  expect_identical(c(ref$rows, ref$cols), c(3L, 4L))
  expect_identical(rc_matrix_ref(m)$url, ref$url)                       # content hash: stored once
  expect_false(identical(rc_matrix_ref(m + 1)$url, ref$url))
  res <- rc_blob_response(paste0("/", ref$url))
  expect_equal(res$status, 200L)
  expect_identical(res$content_type, "application/octet-stream")
  expect_identical(res$headers[["Content-Encoding"]], "deflate")       # zlib stream (memCompress "gzip")
  bytes <- memDecompress(res$content, "gzip")
  expect_length(bytes, 3L * 4L * 4L)
  back <- matrix(readBin(bytes, "numeric", n = 12L, size = 4L, endian = "little"), 3, 4, byrow = TRUE)
  expect_equal(back, m, tolerance = 1e-6)                               # row-major float32, NA -> NaN
  expect_true(is.nan(back[3, 4]))
  # the bytes are the ones the inline base64 path sends
  expect_identical(jsonlite::base64_dec(megabrowser_matrix_base64(m)), bytes)
  plain <- rc_blob_response(paste0("/", rc_matrix_ref(m * 2, gzip = FALSE)$url))
  expect_null(plain$headers[["Content-Encoding"]])
  expect_identical(plain$content, rc_matrix_float32(m * 2))
})

test_that("unknown, malformed and non-blob paths are not served", {
  expect_null(rc_blob_response("/"))
  expect_null(rc_blob_response("/session/abc/dataobj/x"))
  expect_equal(rc_blob_response("/rc-blob/aaaaaaaaaaaaaaaa")$status, 404L)
  expect_equal(rc_blob_response("/rc-blob/../../etc/passwd")$status, 404L)
  expect_equal(rc_blob_response("/rc-blob/")$status, 404L)
})

test_that("the blob route answers before the app page and leaves other requests alone", {
  calls <- 0L
  app <- list(httpHandler = function(req) { calls <<- calls + 1L; "page" })
  old <- .rc_blob$route; on.exit(.rc_blob$route <- old, add = TRUE)
  routed <- rc_blob_route(app)
  ref <- rc_matrix_ref(matrix(1:6 / 7, 2, 3))
  req <- list(REQUEST_METHOD = "GET", PATH_INFO = paste0("/", ref$url))
  expect_equal(routed$httpHandler(req)$status, 200L)
  expect_equal(calls, 0L)
  expect_identical(routed$httpHandler(list(REQUEST_METHOD = "GET", PATH_INFO = "/")), "page")
  req$REQUEST_METHOD <- "POST"
  expect_identical(routed$httpHandler(req), "page")
  expect_equal(calls, 2L)
})

test_that("references are used only in real sessions of a process with the route, never with access control", {
  old <- .rc_blob$route; on.exit(.rc_blob$route <- old, add = TRUE)
  .rc_blob$route <- TRUE
  expect_false(rc_blob_route_active(NULL))                              # no session (tests, scripts)
  expect_false(rc_blob_route_active(shiny::MockShinySession$new()))
  real <- structure(list(), class = "ShinySession")
  expect_true(rc_blob_route_active(real))
  expect_true(rc_blob_route_active(structure(list(), class = "session_proxy")))
  withr::with_options(list(RiboCrypt.blob_route = FALSE), expect_false(rc_blob_route_active(real)))
  .rc_blob$route <- NULL
  expect_false(rc_blob_route_active(real))
})

test_that("megabrowser widget JSON: inline base64 without the route, a reference with it (same matrix)", {
  set.seed(3)
  m <- matrix(runif(40), 5, 8)
  payload <- function() list(x = list(data = list(list(type = "heatmap", z = m, meta = list(rc_mega_rows = 5L))),
                                      attrs = list(a = 1), visdat = list(b = 2)), evals = character())
  inline <- jsonlite::fromJSON(megabrowser_widget_json(payload()), simplifyVector = FALSE)
  expect_match(inline$x$data[[1]]$z, "^window.rcMegaDecode\\('")
  expect_null(inline$x$data[[1]]$meta$rc_blob)
  old <- .rc_blob$route; on.exit(.rc_blob$route <- old, add = TRUE)
  .rc_blob$route <- TRUE
  real <- structure(list(), class = "ShinySession")
  by_ref <- withr::with_options(list(RiboCrypt.blob_min_bytes = 1), shiny::withReactiveDomain(real,
    jsonlite::fromJSON(megabrowser_widget_json(payload()), simplifyVector = FALSE)))
  ref <- by_ref$x$data[[1]]$meta$rc_blob$z
  expect_identical(c(ref$rows, ref$cols), c(5L, 8L))
  # placeholder until the client has the bytes: one number (an all-null z made heatmapgl throw on the first draw)
  expect_identical(by_ref$x$data[[1]]$z, list(list(0L)))
  with_zmin <- payload(); with_zmin$x$data[[1]]$zmin <- 0.25
  by_ref_zmin <- withr::with_options(list(RiboCrypt.blob_min_bytes = 1), shiny::withReactiveDomain(real,
    jsonlite::fromJSON(megabrowser_widget_json(with_zmin), simplifyVector = FALSE)))
  expect_identical(by_ref_zmin$x$data[[1]]$z, list(list(0.25)))
  expect_length(by_ref$evals, 0L)
  expect_identical(by_ref$x$data[[1]]$meta$rc_mega_rows, 5L)
  expect_null(by_ref$x$attrs)
  expect_identical(memDecompress(rc_blob_response(paste0("/", ref$url))$content, "gzip"), rc_matrix_float32(m))
  # small matrices stay inline (default threshold 256 KB)
  small <- shiny::withReactiveDomain(real, jsonlite::fromJSON(megabrowser_widget_json(payload()), simplifyVector = FALSE))
  expect_match(small$x$data[[1]]$z, "^window.rcMegaDecode\\('")
})

test_that("the client fetches references, restyles and falls back to the websocket rows", {
  js <- paste(readLines(system.file("js", "megabrowser_layout.js", package = "RiboCrypt")), collapse = "\n")
  expect_match(js, "meta.rc_blob", fixed = TRUE)
  expect_match(js, "fetch(ref.url", fixed = TRUE)
  expect_match(js, "new Float32Array(buffer)", fixed = TRUE)
  expect_match(js, "overview: true", fixed = TRUE)
  expect_match(js, "msg.overview", fixed = TRUE)
  expect_match(js, "window.rcMegaRows", fixed = TRUE)
})

test_that("rc_plotly_slim drops only the R build state from the payload", {
  p <- plotly::plot_ly(x = 1:50, y = (1:50)^2, text = paste("lib", 1:50), type = "scatter", mode = "markers")
  full <- plotly::plotly_build(p)
  slim <- plotly::plotly_build(rc_plotly_slim(p))
  j_full <- htmlwidgets:::toJSON(htmlwidgets:::createPayload(full))
  j_slim <- htmlwidgets:::toJSON(htmlwidgets:::createPayload(slim))
  a <- jsonlite::fromJSON(j_full, simplifyVector = FALSE); b <- jsonlite::fromJSON(j_slim, simplifyVector = FALSE)
  expect_setequal(setdiff(names(a$x), names(b$x)), c("attrs", "visdat", "cur_data"))
  a$x[c("attrs", "visdat", "cur_data")] <- NULL
  expect_identical(a, b)
  expect_lt(nchar(j_slim), 0.75 * nchar(j_full))
  expect_identical(rc_plotly_slim("not a plot"), "not a plot")
  # the megabrowser heatmap keeps its own (already slim) writer
  h <- full; attr(h$x, "TOJSON_FUNC") <- megabrowser_widget_json
  expect_identical(attr(rc_plotly_slim(h)$x, "TOJSON_FUNC"), megabrowser_widget_json)
})

test_that("Ortholog plots once the requested gene and the default species are selected", {
  def <- c("Mus musculus", "Rattus norvegicus")
  expect_identical(ortholog_default_targets(c("Homo sapiens", "Mus musculus", "Rattus norvegicus", "Danio rerio"), "Homo sapiens"), def)
  expect_identical(ortholog_default_targets("Homo sapiens", "Homo sapiens"), character())
  expect_false(ortholog_plot_ready("ENSG2", "ENSG1", def, FALSE, def))      # requested gene not selected yet
  expect_false(ortholog_plot_ready("ENSG2", "ENSG2", NULL, FALSE, def))     # species not arrived yet
  expect_false(ortholog_plot_ready(NULL, "ENSG1", "Mus musculus", FALSE, def))
  expect_true(ortholog_plot_ready("ENSG2", "ENSG2", def, FALSE, def))
  expect_true(ortholog_plot_ready(NA_character_, "ENSG1", def, FALSE, def))  # Plot button: current gene
  expect_true(ortholog_plot_ready(NULL, "ENSG1", NULL, TRUE, def))           # later: the user's (empty) choice counts
  expect_true(ortholog_plot_ready(NULL, "ENSG1", NULL, FALSE, character()))  # no other species available
})

test_that("rc_render_plotly renders the same plot as renderPlotly without the build state, also when cached", {
  server <- function(input, output, session) {
    p <- shiny::reactive(plotly::plot_ly(x = 1:20, y = (1:20) * input$k, text = paste("lib", 1:20), type = "scatter", mode = "markers"))
    output$slim <- rc_render_plotly(p()) |> shiny::bindCache(input$k)
    output$full <- plotly::renderPlotly(p())
  }
  shiny::testServer(server, {
    session$setInputs(k = 2)
    slim <- jsonlite::fromJSON(output$slim, simplifyVector = FALSE)
    full <- jsonlite::fromJSON(output$full, simplifyVector = FALSE)
    expect_null(slim$x$attrs); expect_null(slim$x$visdat)
    expect_false(is.null(full$x$attrs))
    strip <- function(x) { x$x[c("attrs", "visdat", "cur_data")] <- NULL; x$x$layout$meta <- NULL; x }
    expect_identical(strip(slim)$x$data, strip(full)$x$data)
    expect_identical(strip(slim)$x$layout, strip(full)$x$layout)
    session$setInputs(k = 3)
    expect_equal(jsonlite::fromJSON(output$slim, simplifyVector = FALSE)$x$data[[1]]$y[[20]], 60)
  })
})

test_that("megabrowser_finite_range keeps the values of range() on every kind of matrix", {
  set.seed(4)
  m <- matrix(runif(600), 20, 30)
  expect_identical(megabrowser_finite_range(m), range(m))
  mi <- matrix(sample.int(50L, 60L, TRUE), 6, 10)
  expect_equal(megabrowser_finite_range(mi), range(mi))
  m[3, 4] <- NA; expect_identical(megabrowser_finite_range(m), range(m, na.rm = TRUE))
  m[5, 6] <- Inf; expect_identical(megabrowser_finite_range(m), range(m, finite = TRUE))
  expect_null(megabrowser_finite_range(matrix(NA_real_, 2, 2)))
  expect_null(megabrowser_finite_range(numeric()))
  expect_identical(megabrowser_finite_range(matrix(c(1, Inf, 3, 2), 2)), c(1, 3))
})

test_that("Meta-loci heatmaps send their matrix as float32 with the same cells and a 4-digit hover", {
  set.seed(5)
  z <- matrix(runif(60), 6, 10, dimnames = list(paste0("SRR", 1:6), -5:4))
  p <- plotly::plotly_build(libmatrix_heatmap_plot(z, factor(rep(c("a", "b"), each = 3)), side = 1:6))
  expect_identical(attr(p$x, "TOJSON_FUNC"), megabrowser_widget_json)
  expect_match(p$x$data[[1]]$hovertemplate, "%{z:.4g}", fixed = TRUE)
  json <- jsonlite::fromJSON(htmlwidgets:::toJSON(htmlwidgets:::createPayload(p)), simplifyVector = FALSE)
  expect_null(json$x$attrs)
  expr <- json$x$data[[1]]$z
  expect_match(expr, "^window.rcMegaDecode\\('")                    # outside an app session: inline base64
  bytes <- jsonlite::base64_dec(sub("^window.rcMegaDecode\\('([^']*)'.*$", "\\1", expr))
  back <- matrix(readBin(bytes, "numeric", n = 60L, size = 4L, endian = "little"), 6, 10, byrow = TRUE)
  expect_equal(back, unname(signif(z, 4)), tolerance = 1e-6)
  expect_equal(unlist(json$x$data[[2]]$x), 1:6)                      # the side bars are untouched
  js <- paste(readLines(system.file("js", "megabrowser_layout.js", package = "RiboCrypt")), collapse = "\n")
  expect_match(js, "function loadTraceBlobs", fixed = TRUE)
  expect_match(js, "_blob_missing", fixed = TRUE)
})
