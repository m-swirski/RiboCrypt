# Extra colourings of the Select UMAP (B2.1): value vectors, metric / grade columns, axis meaning, controller.

gene_dt <- function(runs, cpm, symbol = "ALB", source = "precomputed") {
  dt <- data.table::data.table(Run = runs, cds = cpm, lib_size = 1e6, cpm = cpm)
  data.table::setattr(dt, "gene", data.table::data.table(gene_id = "ENSG1", symbol = symbol, tx_name = "ENST1"))
  data.table::setattr(dt, "rc_product", list(source = source, status = "hit"))
  dt
}
bytes <- function(b64) as.integer(jsonlite::base64_dec(b64))

test_that("values are quantised to one byte per library, 255 = no value", {
  expect_identical(rc_umap_extra_quantise(c(0, 5, 10, NA, -3, 99, Inf), 0, 10), c(0L, 127L, 254L, 255L, 0L, 254L, 255L))
  expect_error(rc_umap_extra_quantise(1:3, 2, 2), "limits")
  expect_identical(bytes(rc_umap_extra_bytes(c(0L, 254L, 255L, 17L))), c(0L, 254L, 255L, 17L))
  expect_error(rc_umap_extra_bytes(c(1L, 256L)), "0..255")
  expect_identical(rc_umap_extra_id("gene"), "x:gene"); expect_identical(rc_umap_extra_id("metric", "frame0"), "x:metric:frame0")
})

test_that("gene colouring: log10(CPM + 1) in payload order, 0 to the highest library, grey for libraries without a value", {
  dt <- gene_dt(c("SRR3", "SRR1", "SRR2", "SRR9"), c(999, 0, 9, 5))
  col <- rc_umap_gene_column(dt, c("SRR1", "SRR2", "SRR3", "SRR4"))     # SRR4 has no count, SRR9 is not on the UMAP
  expect_identical(col$id, "x:gene"); expect_identical(col$type, "num"); expect_identical(col$label, "ALB expression")
  expect_identical(col$unit, "log10(CPM + 1)"); expect_identical(col$back, "log10p1")
  expect_equal(c(col$lo, col$hi), c(0, 3)); expect_identical(col$n_missing, 1L)
  q <- bytes(col$b64)
  expect_identical(q, c(0L, as.integer(round(254 / 3)), 254L, 255L))
  expect_match(col$note, "log10\\(CPM \\+ 1\\)"); expect_match(col$note, "per million P-sites on mRNA"); expect_match(col$note, "CPM 999")
  expect_match(col$note, "2 of 3 libraries have at least 1 CPM")
  expect_false(grepl("live", col$note))
  expect_match(rc_umap_gene_column(gene_dt(c("SRR1", "SRR2"), c(1, 2), source = "live"), c("SRR1", "SRR2"))$note, "Counted live")
  # a gene without any P-site: all libraries at the low end, limits still valid
  zero <- rc_umap_gene_column(gene_dt(c("SRR1", "SRR2"), c(0, 0)), c("SRR1", "SRR2"))
  expect_identical(bytes(zero$b64), c(0L, 0L)); expect_gt(zero$hi, zero$lo)
  expect_null(rc_umap_gene_column(dt, c("SRR7", "SRR8")))                 # no library of the UMAP has a value
  expect_null(rc_umap_gene_column(NULL, "SRR1"))
  # no symbol: the gene id names the colouring
  expect_identical(rc_umap_gene_column(gene_dt(c("SRR1", "SRR2"), c(1, 2), symbol = ""), c("SRR1", "SRR2"))$label, "ENSG1 expression")
})

test_that("gene colouring reads the gene_by_library product and its live fallback (same values)", {
  fx <- gbl_fixture()
  gene_by_library_build(fx$collection, fx$reference, fx$out, read_table = fx$read_table)
  runs <- rev(fx$runs)
  withr::local_options(RiboCrypt.gene_by_library = fx$out)
  dt <- gene_by_library_read(fx$collection, "ALPHA", regions = "cds")
  col <- rc_umap_gene_column(dt, runs)
  expect_identical(col$source, "precomputed"); expect_identical(col$symbol, "ALPHA"); expect_identical(col$n_missing, 0L)
  expected <- log10(dt$cpm[match(runs, dt$Run)] + 1)
  expect_identical(bytes(col$b64), rc_umap_extra_quantise(expected, 0, max(expected)))
  q <- bytes(col$b64)
  expect_true(all(q[match(fx$runs[1:3], runs)] > max(q[match(fx$runs[4:12], runs)])))   # study S1 expresses the gene strongly
})

test_that("library metrics: offered from the product with labels and units; colour limits 1st to 99th percentile", {
  m <- data.table::data.table(Run = paste0("SRR", 1:200), frame0 = seq(20, 90, length.out = 200), score_TOP = stats::rnorm(200),
                              cds_reads = 10^seq(3, 8, length.out = 200), other_metric = 1:200, text = "x")
  spec <- rc_umap_metric_specs(m)
  expect_identical(spec$name, c("frame0", "score_TOP", "cds_reads", "other_metric"))
  expect_identical(spec$id[1], "x:metric:frame0")
  expect_identical(spec$label[1:2], c("Frame 0 usage", "5'TOP score (deprecated: ribosomal proteins vs matched background - study median)"))
  expect_identical(spec$unit, c("% of CDS P-sites", "log2 CPM vs expression-matched background, study median subtracted", "P-sites", ""))
  expect_identical(spec$scale, c("linear", "linear", "log", "linear"))
  expect_identical(nrow(rc_umap_metric_specs(NULL)), 0L)
  runs <- c("SRR200", "SRR1", "missing", "SRR100")
  col <- rc_umap_metric_column(m, "frame0", runs)
  expect_identical(col$id, "x:metric:frame0"); expect_identical(col$n_missing, 1L); expect_identical(col$scale, "linear")
  q <- bytes(col$b64)
  expect_identical(q[3], 255L); expect_gt(q[1], q[4]); expect_gt(q[4], q[2])
  expect_gt(col$lo, col$min); expect_lt(col$hi, col$max)                 # 1st / 99th percentile inside the range
  depth <- rc_umap_metric_column(m, "cds_reads", m$Run)
  expect_identical(depth$scale, "log")
  expect_equal(diff(bytes(depth$b64)[c(50, 100, 150)]), c(52, 52), tolerance = 2)   # equal steps on the log scale
  expect_null(rc_umap_metric_column(m, "text", runs)); expect_null(rc_umap_metric_column(m, "nope", runs))
})

test_that("QC grade: categorical in the order A to D with colour-vision safe colours, ungraded libraries grey", {
  grades <- data.frame(Run = paste0("SRR", 1:6), grade = c("A", "D", "B", "not graded", "A", "C"))
  col <- rc_umap_grade_column(grades, c("SRR6", "SRR5", "SRR4", "SRR3", "SRR2", "SRR99"))
  expect_identical(col$type, "cat"); expect_identical(col$levels, c("A", "B", "C", "D", "not graded")); expect_identical(col$missing, 4L)
  expect_identical(bytes(col$b64), c(2L, 0L, 4L, 1L, 3L, 4L)); expect_identical(col$n_missing, 2L)
  expect_identical(col$colors, unname(rc_umap_grade_colours()))
  only <- rc_umap_grade_column(grades[c(1, 5), ], c("SRR1", "SRR5"))
  expect_identical(only$levels, "A"); expect_identical(only$missing, -1L); expect_identical(only$colors, "#184f95")
  expect_null(rc_umap_grade_column(grades[4, ], "SRR4")); expect_null(rc_umap_grade_column(NULL, "SRR1"))
  expect_false(any(rc_umap_grade_colours() %in% qc_grade_colours()[c("B", "C")]))   # the QC page's green / orange pair fails for deuteranopes
})

test_that("axis meaning: stored label (with 'weak') and within-study correlations, only for the current UMAP fit", {
  dir <- withr::local_tempdir(); staged <- withr::local_tempdir()
  write_axes <- function(dir, md5) {
    utils::write.csv(data.frame(axis = 1:2, label = c("acute SASP (+; weak), EMT (-; weak)", "EMT (-), acute SASP (+)"), source_md5 = md5),
                     file.path(dir, "UMAP_2d_axis_annotations.csv"), row.names = FALSE)
    utils::write.csv(data.frame(dim = 2, axis = rep(1:2, each = 3), module = rep(c("EMT", "acute SASP", "hypoxia"), 2), n = 100, n_within = 90,
                                pearson = c(-0.05, -0.02, 0.06, -0.3, 0.2, 0.01), within_study = c(-0.0987, 0.1938, 0.0814, -0.41, 0.25, NA),
                                source_md5 = md5), file.path(dir, "UMAP_2d_axis_associations.csv"), row.names = FALSE)
  }
  write_axes(dir, "abc")
  ax <- rc_umap_axis_meaning(dir, "2d", source_md5 = "abc")
  expect_length(ax, 2L)
  expect_identical(ax[[1]]$label, "acute SASP (+; weak), EMT (-; weak)")      # the word "weak" is kept
  expect_match(ax[[1]]$tip, "Within-study Pearson correlation", fixed = TRUE)
  expect_match(ax[[1]]$tip, "acute SASP +0.19, EMT -0.10, hypoxia +0.08", fixed = TRUE)   # strongest first
  expect_match(ax[[1]]$tip, "90 libraries of studies with >= 3 libraries", fixed = TRUE)
  expect_match(ax[[1]]$tip, "\"weak\" = |r| < 0.2", fixed = TRUE)
  expect_identical(vapply(ax[[2]]$rows, function(r) r$module, ""), c("EMT", "acute SASP"))   # a missing correlation is not shown
  expect_null(rc_umap_axis_meaning(dir, "2d", source_md5 = "other"))           # annotation of an older fit: nothing is shown
  expect_null(rc_umap_axis_meaning(dir, "3d", source_md5 = "abc"))             # no file for this embedding
  # a staged annotation of the current fit wins over a stale one in the reference
  write_axes(staged, "new")
  expect_length(rc_umap_axis_meaning(dir, "2d", source_md5 = "new", annotation_dirs = c(staged, dir)), 2L)
  # without the association table the label alone is shown
  unlink(file.path(dir, "UMAP_2d_axis_associations.csv"))
  lab <- rc_umap_axis_meaning(dir, "2d", source_md5 = "abc")
  expect_null(lab[[1]]$rows); expect_match(lab[[1]]$tip, "Exploratory association")
  # the md5 comes from the coordinate table when it is not given
  writeLines("coords", file.path(dir, "UMAP_by_gene_counts.fst"))
  expect_null(rc_umap_axis_meaning(dir, "2d"))
  write_axes(dir, unname(tools::md5sum(file.path(dir, "UMAP_by_gene_counts.fst"))))
  expect_length(rc_umap_axis_meaning(dir, "2d"), 2L)
})

test_that("the static gene box; the URL gene is read on the client", {
  expect_match(paste(readLines(system.file("js", "umap_colour_extra.js", package = "RiboCrypt")), collapse = "\n"), 'q0.get("colour_gene")', fixed = TRUE)
  html <- as.character(observatory_colour_by_ui("sel-umap_view"))
  expect_match(html, 'id="sel-umap_view_extra_bar"', fixed = TRUE); expect_match(html, 'data-umap="sel-umap_view"', fixed = TRUE)
  expect_match(html, "Colour by gene", fixed = TRUE); expect_match(html, 'type="search"', fixed = TRUE)
  expect_identical(html, as.character(observatory_colour_by_ui("sel-umap_view")))   # static (the page HTML is cached)
  expect_true(file.exists(system.file("js", "umap_colour_extra.js", package = "RiboCrypt")))
  expect_true(file.exists(system.file("js", "umap_colour_extra.css", package = "RiboCrypt")))
})

test_that("controller: options on ready, a gene request sends one compact column, errors are messages", {
  fx <- gbl_fixture()
  gene_by_library_build(fx$collection, fx$reference, fx$out, read_table = fx$read_table)
  withr::local_options(RiboCrypt.gene_by_library = fx$out, RiboCrypt.library_metrics = NULL, RiboCrypt.library_qc = NULL, RiboCrypt.umap_axis_dir = NULL)
  testthat::local_mocked_bindings(rc_collection_dir = function(df) fx$collection,
    collection_lib_sizes_file = function(df) file.path(fx$collection, "QC_STATS", "libSizes_gene_mrna.rds"))
  testthat::local_mocked_bindings(name = function(x) "all_samples-Test_species", refFolder = function(x) fx$reference, .package = "ORFik")
  testthat::local_mocked_bindings(organism = function(object) "Test species", .package = "BiocGenerics")
  ctx <- shiny::reactiveVal(NULL); sent <- list(); ctl <- NULL
  host <- function(input, output, session) {
    session$sendCustomMessage <- function(type, message) sent[[length(sent) + 1L]] <<- list(type = type, message = message)
    ctl <<- observatory_colour_by_controller(input, output, session, experiment = shiny::reactive("df"),
                                     umap_runs = shiny::reactive(fx$runs), gene = shiny::reactive(ctx()))
  }
  last <- function() sent[[length(sent)]]$message
  shiny::testServer(host, {
    session$setInputs(umap_view_ready = list(nonce = 1))
    expect_identical(sent[[1]]$type, "rcUmapExtra"); expect_identical(last()$op, "options")
    expect_false(last()$active)                                        # nothing active: the client may send the URL gene
    expect_identical(last()$n, 12L); expect_length(last()$metrics, 0L); expect_false(last()$grade); expect_null(last()$ctx)
    session$setInputs(umap_view_extra = list(kind = "gene", value = "alpha", nonce = 1))
    expect_identical(last()$op, "column"); expect_identical(last()$column$label, "ALPHA expression")
    expect_identical(nchar(last()$column$b64), 16L)                    # 12 libraries = 12 bytes
    expect_identical(ctl$active()$kind, "gene")
    session$setInputs(umap_view_extra = list(kind = "gene", value = "NOPE", nonce = 2))
    expect_identical(last()$op, "status"); expect_identical(last()$kind, "error"); expect_match(last()$text, "not a gene of Test species")
    expect_identical(ctl$active()$value, "G1")       # the picture did not change
    session$setInputs(umap_view_extra = list(kind = "metric", value = "frame0", nonce = 3))
    expect_match(last()$text, "not available")
    session$setInputs(umap_view_extra = list(kind = "evil", value = "x", nonce = 4))
    expect_match(last()$text, "not available")                         # unknown kinds are ignored
    n <- length(sent)
    session$setInputs(umap_view_ready = list(nonce = 2))                # new embedding: options, then the active gene again
    expect_identical(vapply(sent[(n + 1):length(sent)], function(m) m$message$op, ""), c("options", "column"))
    ctx(list(id = "ALPHA-G1", label = "ALPHA")); session$flushReact()
    expect_identical(last()$op, "ctx"); expect_identical(last()$ctx$label, "ALPHA")
    session$setInputs(umap_view_extra = list(kind = "off", value = "", nonce = 5))
    expect_null(ctl$active())
  })
})

test_that("the browser side: columns, grade colours, hover values, uniform ramp", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript tests")
  withr::local_envvar(RIBOCRYPT_UMAP_CANVAS_JS = system.file("js", "umap_canvas.js", package = "RiboCrypt"),
                      RIBOCRYPT_UMAP_EXTRA_JS = system.file("js", "umap_colour_extra.js", package = "RiboCrypt"))
  result <- suppressWarnings(system2(node, c("--test", shQuote(test_path("js", "umap-colour-extra.cjs"))), stdout = TRUE, stderr = TRUE))
  expect_null(attr(result, "status"), info = paste(result, collapse = "\n"))
})

test_that("the renderer reads the column the R side writes", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript tests")
  col <- rc_umap_gene_column(gene_dt(paste0("SRR", 1:4), c(0, 9, 99, 999)), c("SRR4", "SRR3", "SRR2", "SRR1", "SRR0"))
  file <- withr::local_tempfile(fileext = ".json"); writeLines(jsonlite::toJSON(col, auto_unbox = TRUE, digits = NA), file)
  js <- sprintf("require(%s);const X=require(%s);const c=X.makeColumn(JSON.parse(require('fs').readFileSync(%s,'utf8')),5);
    console.log(JSON.stringify({q:Array.from(c.q),cpm:Array.from(c.q).map(q=>X.backValue(c,q)),label:c.label,unit:c.unit}));",
    jsonlite::toJSON(system.file("js", "umap_canvas.js", package = "RiboCrypt"), auto_unbox = TRUE),
    jsonlite::toJSON(system.file("js", "umap_colour_extra.js", package = "RiboCrypt"), auto_unbox = TRUE), jsonlite::toJSON(file, auto_unbox = TRUE))
  script <- withr::local_tempfile(fileext = ".cjs"); writeLines(js, script)
  out <- jsonlite::fromJSON(system2(node, shQuote(script), stdout = TRUE), simplifyVector = FALSE)
  expect_identical(unlist(out$q), c(254L, 169L, 85L, 0L, 255L))
  expect_equal(unlist(out$cpm[1:4]), c(999, 99, 9, 0), tolerance = 0.03)      # 254 steps: the hover value is approximate
  expect_null(out$cpm[[5]]); expect_identical(out$unit, "log10(CPM + 1)")
})
