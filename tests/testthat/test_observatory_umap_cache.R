test_that("precomputed UMAP cache is rejected for stale sources or collections", {
  p <- structure(list(),class="plotly")
  x <- list(schema=8L,source_md5="old",plotly_version="1",runs=c("A","B"),plot=p)
  expect_true(rc_umap_cache_valid(x,"old",c("A","B"),"1"))
  expect_false(rc_umap_cache_valid(x,"changed",c("A","B"),"1"))
  expect_false(rc_umap_cache_valid(x,"old",c("B","A"),"1"))
  expect_false(rc_umap_cache_valid(x,"old",c("A","B"),"2"))
  expect_null(rc_umap_cached_plot(NULL,c("tissue","cell_line"),"2d",c(1,2)))
})

test_that("UMAP axes use one projection and do not modify the caller's data", {
  x <- data.table::data.table(`UMAP 1`=1:3,`UMAP 2`=4:6,`UMAP 3`=7:9,
    color_column=c("A","B","A"),BioProject="P",sample=c("A","B","C"),
    author="a",inhibitors="none",tissues_cell_lines="t | c")
  original <- data.table::copy(x)
  p <- umap_plot(x,color.by=c("tissue","cell_line"),template=observatoryUmapPlotlyTemplate(),axes=c(3,2))
  expect_identical(x,original)
  expect_true(all(unlist(lapply(p$x$data, `[[`, "x")) %in% 7:9))
  expect_identical(p$x$layout$xaxis$title,"UMAP 3")
  expect_error(umap_plot(x,axes=c(1,1)),"different")
  expect_error(umap_plot(x,axes=c(1,6)),"not present")
})

test_that("a stale table fallback never exposes samples outside the collection", {
  x <- data.table::data.table(sample=c("a","b","c"),`UMAP 1`=1:3)
  expect_identical(rc_umap_align_runs(x,c("a","b","c")),x)
  expect_warning(y <- rc_umap_align_runs(x,c("b","a","new")),"samples differ")
  expect_identical(y$sample,c("b","a"))
  expect_error(rc_umap_align_runs(x,"not-present"),"no samples")
})

test_that("a missing provenance hash cannot validate a cache", {
  p <- structure(list(), class = "plotly")
  x <- list(schema=7L, source_md5=NA_character_, plotly_version="1", runs="A", plot=p)
  expect_false(rc_umap_cache_valid(x, NA_character_, "A", "1"))
})

test_that("axis annotations follow the selected fit and fail closed when stale", {
  dir <- tempfile(); dir.create(dir); on.exit(unlink(dir, recursive=TRUE))
  source <- file.path(dir, "embedding.fst"); writeLines("coordinates", source)
  annotation <- file.path(dir, "annotations.csv")
  a <- data.frame(axis=1:3, label=c("A +", "B -", "C +"),
                  source_md5=unname(tools::md5sum(source)))
  write.csv(a, annotation, row.names=FALSE)
  Sys.setFileTime(annotation, Sys.time()+2)
  p <- observatoryUmapPlotlyTemplate()
  q <- plotly::plotly_build(rc_umap_apply_axis_annotations(p, source, annotation, 3L, c(2L,3L)))
  expect_identical(q$x$layout$xaxis$title, "UMAP 2 (Enriched: B -)")
  expect_identical(q$x$layout$yaxis$title, "UMAP 3 (Enriched: C +)")
  expect_identical(rc_umap_apply_axis_annotations(p, source, annotation, 4L, c(2L,3L)), p)
  a$source_md5 <- "wrong"; write.csv(a, annotation, row.names=FALSE)
  expect_identical(rc_umap_apply_axis_annotations(p, source, annotation, 3L, c(2L,3L)), p)
  a$source_md5 <- unname(tools::md5sum(source)); write.csv(a, annotation, row.names=FALSE)
  Sys.setFileTime(annotation, Sys.time()-10)
  expect_identical(rc_umap_apply_axis_annotations(p, source, annotation, 3L, c(2L,3L)), p)
})


test_that("prebuilt UMAP widgets skip only the redundant Plotly rebuild", {
  p <- observatoryUmapPlotlyTemplate()
  p <- plotly::plotly_build(p)
  class(p) <- c("rc_umap_prebuilt", class(p))
  expect_identical(plotly::plotly_build(p), p)
  expect_s3_class(p, "plotly")
})

test_that("compact UMAP hover retains the Run and every metadata field", {
  x <- data.table::data.table(`UMAP 1`=1, `UMAP 2`=2,
    color_column="kidney | HEK", BioProject="PRJ123", sample="SRR1",
    author="Smith", inhibitors="chx", tissues_cell_lines="kidney | HEK")
  p <- umap_plot(x, color.by=c("tissue","cell_line"),
                 template=observatoryUmapPlotlyTemplate())
  t <- p$x$data[[1]]
  expect_identical(t$text, "SRR1")
  # one data trace for all points: the tissue | cell line label is kept per point
  expect_equal(unname(t$customdata[1,]), c("PRJ123", "Smith", "chx", "kidney | HEK"))
  expect_match(t$hovertemplate, "Run ID: %{text}", fixed=TRUE)
  expect_match(t$hovertemplate, "%{customdata[3]}", fixed=TRUE)
  expect_identical(t$type, "scattergl")
  expect_identical(p$x$data[[2]]$name, "kidney | HEK")
})

test_that("UMAP draws all points in one WebGL trace with per-point group colours", {
  x <- data.table::data.table(`UMAP 1`=1:3, `UMAP 2`=4:6,
    color_column=c("b | y", "a | x", "b | y"), BioProject="PRJ1", sample=c("R1", "R2", "R3"),
    author="A", inhibitors="chx", tissues_cell_lines=c("b | y", "a | x", "b | y"))
  p <- umap_plot(x, color.by=c("tissue","cell_line"), template=observatoryUmapPlotlyTemplate())
  expect_length(p$x$data, 3L)
  t <- p$x$data[[1]]
  expect_identical(t$type, "scattergl"); expect_false(t$showlegend)
  expect_identical(t$text, c("R1", "R2", "R3"))
  # 0-based group index per point (sorted group order), read by the legend/selection JS
  expect_identical(p$x$layout$meta$rcPointGroup, c(1L, 0L, 1L))
  pal <- umap_plot_palette(2L)
  expect_equal(unname(t$marker$color), unname(pal[c(2L, 1L, 2L)]))
  legend <- p$x$data[-1]
  expect_identical(vapply(legend, `[[`, character(1), "name"), c("a | x", "b | y"))
  expect_true(all(vapply(legend, function(l) identical(l$hoverinfo, "skip") && isTRUE(l$showlegend), logical(1))))
})

test_that("compact UMAP payload: rounded coordinates, no empty per-trace styles, legend drawn after first paint", {
  x <- data.table::data.table(`UMAP 1`=c(1.23456789, 2), `UMAP 2`=c(-3.98765432, 4),
    color_column=c("a | x", "b | y"), BioProject="PRJ1", sample=c("R1", "R2"),
    author="A", inhibitors="chx", tissues_cell_lines=c("a | x", "b | y"))
  p <- umap_plot(x, color.by=c("tissue","cell_line"), template=observatoryUmapPlotlyTemplate())
  expect_equal(p$x$data[[1]]$x[1], 1.235); expect_equal(p$x$data[[1]]$y[1], -3.988)
  expect_null(p$x$data[[1]]$error_x); expect_null(p$x$data[[1]]$error_y); expect_null(p$x$data[[1]]$line)
  expect_false(p$x$layout$showlegend)
  expect_true(p$x$layout$meta$rcDeferredLegend)
  expect_true(all(vapply(p$x$data[-1], function(t) isTRUE(t$showlegend), logical(1))))
})

test_that("SVG compatibility conversion does not mutate the cached widget", {
  old <- options(ribocrypt.umap_webgl=FALSE); on.exit(options(old), add=TRUE)
  p <- observatoryUmapPlotlyTemplate()
  q <- rc_umap_svg_fallback(p)
  expect_identical(p$x$data[[1]]$type, "scattergl")
  expect_identical(q$x$data[[1]]$type, "scatter")
})

test_that("precomputed cache uses the UMAP/collection intersection, like the live view, and says how many were left out", {
  runs <- c("SRR1", "SRR2", "SRR3", "SRR4", "SRR5")
  dt <- data.table::data.table(sample = c("SRR2", "SRR1", "SRR4"), `UMAP 1` = 1:3, `UMAP 2` = 4:6,
                               tissue = "t", cell_line = "c", BioProject = "P", author = "a", inhibitors = "none",
                               tissues_cell_lines = "t | c")
  exp <- structure(list(), class = "fake_exp")
  path <- withr::local_tempfile(fileext = ".rds")
  src <- withr::local_tempfile(fileext = ".fst"); writeLines("x", src)
  local_mocked_bindings(rc_access_context = function() NULL, rc_umap_source_file = function(df) src,
                        rc_umap_cache_source_hash = function(df) "md5",
                        load_data_umap_internal = function(species, color.by, embedding) {
                          d <- rc_umap_align_runs(data.table::copy(dt), runs)   # what the live loader does (warns)
                          d[, color_column := paste(tissue, cell_line, sep = " | ")]
                          d
                        })
  local_mocked_bindings(name = function(x) "all_samples-Test", runIDs = function(x) runs, .package = "ORFik")
  expect_message(precompute_observatory_umap(exp, path), "2 of 5 collection libraries have no UMAP coordinates.*SRR3, SRR5")
  x <- readRDS(path)
  expect_identical(x$runs, runs)                       # the cache key stays the collection's Run list
  expect_true(rc_umap_cache_valid(x, "md5", runs, as.character(utils::packageVersion("plotly"))))
  txt <- paste(unlist(lapply(x$plot$x$data, function(tr) c(tr$text, tr$hovertext, tr$customdata)), use.names = FALSE), collapse = " ")
  expect_true(all(vapply(c("SRR1", "SRR2", "SRR4"), grepl, logical(1), x = txt)))
  expect_false(any(vapply(c("SRR3", "SRR5"), grepl, logical(1), x = txt)))
  expect_silent(rc_umap_cache_message_dropped(runs, runs))
})
