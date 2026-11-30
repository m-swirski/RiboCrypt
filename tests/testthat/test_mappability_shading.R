library(GenomicRanges)
library(data.table)

# Tiny store in the rc_mappability_v1 layout (see test_mappability_strip.R): one chromosome, one bin.
write_shading_store <- function(dir, exact_def, exact_nu, le_def = NULL, le_nu = NULL, seqlevel = "1") {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  idx <- list()
  put <- function(d, track, part) {
    if (is.null(d)) d <- data.frame(start = integer(), end = integer(), strand = integer())
    d <- as.data.table(d)
    d[, chr := rep(1L, nrow(d))]
    setcolorder(d, c("chr", "start", "end", "strand"))
    setorder(d, chr, start, strand)
    fst::write_fst(d, file.path(dir, paste0(track, "_", part, ".fst")))
    if (nrow(d)) idx[[length(idx) + 1L]] <<- data.table(track = track, part = part, chr = 1L, bin = 0L,
                                                         from = 1L, to = nrow(d))
  }
  put(exact_def, "exact", "def"); put(exact_nu, "exact", "nu")
  put(le_def, "le2mm", "def"); put(le_nu, "le2mm", "nu")
  fst::write_fst(rbindlist(idx), file.path(dir, "index.fst"))
  saveRDS(list(version = "rc_mappability_v1", organism = "Homo sapiens", seqlevels = seqlevel, bin = 1e6,
               k = 28L, psite_offset = 12L,
               tracks = list(exact = list(label = "unique (perfect match)", short = "unique",
                                          anchor = "psite_stranded", shift = c(plus = 0L, minus = 0L)),
                             le2mm = list(label = "<=2 mismatches", short = "≤2 mm",
                                          anchor = "kmer_start_forward", shift = c(plus = 12L, minus = 15L)))),
          file.path(dir, "meta.rds"))
  dir
}

# exons 1001-1100 and 1401-1500 (+ strand); second half of exon 1 non-unique (display x 51-100)
shading_store_fixture <- function() {
  write_shading_store(
    tempfile("rc_shade"),
    exact_def = data.frame(start = c(1001L, 1401L), end = c(1100L, 1500L), strand = 1L),
    exact_nu = data.frame(start = 1051L, end = 1100L, strand = 1L, n = NA_integer_))
}

with_store_option <- function(dir, code) {
  old <- options(RiboCrypt.mappability_store = dir)
  on.exit(options(old))
  force(code)
}

display_plus <- GRangesList(tx1 = GRanges("1", IRanges(c(1001L, 1401L), c(1100L, 1500L)), "+"))

test_that("shading is off by default and its cache-key part is empty when off", {
  old <- options(RiboCrypt.mappability_shading = NULL)
  on.exit(options(old))
  expect_false(rc_mappability_shading_default())
  expect_identical(rc_mappability_shading_threshold(), 0.5)
  expect_identical(rc_mappability_shading_threshold(2), 1)
  expect_identical(rc_mappability_shading_threshold("x"), 0.5)
  expect_null(browser_mappability_shading_hash(list()))
  expect_null(browser_mappability_shading_hash(list(mappability_shading = FALSE)))
  expect_match(browser_mappability_shading_hash(list(mappability_shading = TRUE)), "^mapshade:0.5")
  expect_null(browser_dual_mappers_hash(list(dual_mappers = FALSE)))
  expect_identical(browser_dual_mappers_hash(list(dual_mappers = TRUE)), "dual_mappers")
  expect_null(mappability_shading_controller(FALSE, NULL, display_plus))
})

test_that("shading regions come from the store: low-uniqueness blocks merged into display intervals", {
  dir <- shading_store_fixture()
  with_store_option(dir, {
    s <- mappability_shading_regions(NULL, display_plus, threshold = 0.5)
    expect_identical(s$source, "exact")
    expect_identical(s$regions, data.table(x0 = 51L, x1 = 100L))
    # threshold 0: nothing is below it
    expect_identical(nrow(mappability_shading_regions(NULL, display_plus, threshold = 0)$regions), 0L)
    # coarse blocks: 2 blocks of 100 nt, first one 50 % unique -> shaded only at threshold > 0.5
    s2 <- mappability_shading_regions(NULL, display_plus, threshold = 0.6, max_blocks = 2L)
    expect_identical(s2$regions, data.table(x0 = 1L, x1 = 100L))
    expect_identical(nrow(mappability_shading_regions(NULL, display_plus, threshold = 0.5,
                                                      max_blocks = 2L)$regions), 0L)
  })
})

test_that("species without mappability data give no shading and no error", {
  with_store_option(file.path(tempdir(), "no_such_store"), {
    expect_null(mappability_shading_regions(NULL, display_plus))
    expect_null(mappability_shading_controller(TRUE, NULL, display_plus))
  })
  # locus outside the store domain
  dir <- shading_store_fixture()
  with_store_option(dir, {
    far <- GRangesList(GRanges("1", IRanges(500000L, 500100L), "+"))
    expect_null(mappability_shading_regions(NULL, far))
  })
})

test_that("bigWig fallback reads the viewed window (1/N values, P-site shift 12 / 15)", {
  skip_if_not_installed("rtracklayer")
  bw <- tempfile(fileext = ".bw")
  gr <- GRanges("1", IRanges(1:3000, width = 1), score = 1)
  gr$score[1040:1060] <- 0.25    # k-mer starts with 4 sites
  seqlengths(gr) <- c("1" = 3000L)
  rtracklayer::export.bw(gr, bw)
  plus <- GRanges("1", IRanges(1001L, 1100L), "+")
  b <- mappability_bigwig_blocks(bw, plus, max_blocks = 1500L)
  low <- mappability_shading_merge(b[b$frac < 0.5])
  expect_identical(low, data.table(x0 = 52L, x1 = 72L))        # P-site = start + 12
  minus <- GRanges("1", IRanges(1001L, 1100L), "-")
  b <- mappability_bigwig_blocks(bw, minus, max_blocks = 1500L)
  low <- mappability_shading_merge(b[b$frac < 0.5])
  expect_identical(low, data.table(x0 = 26L, x1 = 46L))        # genomic 1055-1075, display reversed
  # chromosome naming style "chr1" is matched to "1"
  b2 <- mappability_bigwig_blocks(bw, GRanges("chr1", IRanges(1001L, 1100L), "+"))
  expect_identical(mappability_shading_merge(b2[b2$frac < 0.5]), data.table(x0 = 52L, x1 = 72L))
})

test_that("merging caps the number of shaded intervals by closing the smallest gaps", {
  low <- data.table(x0 = seq(1L, 991L, by = 10L), x1 = seq(2L, 992L, by = 10L), frac = 0)
  expect_identical(nrow(mappability_shading_merge(low, max_regions = 1000L)), 100L)
  m <- mappability_shading_merge(low, max_regions = 7L)
  expect_lte(nrow(m), 7L)
  expect_identical(min(m$x0), 1L); expect_identical(max(m$x1), 992L)
  touching <- data.table(x0 = c(1L, 6L, 20L), x1 = c(5L, 10L, 25L))
  expect_identical(mappability_shading_merge(touching), data.table(x0 = c(1L, 20L), x1 = c(10L, 25L)))
})

test_that("shading shapes sit behind each coverage track and survive the shared-x subplot", {
  p1 <- plotly::plot_ly(x = 1:10, y = 1:10, type = "scatter", mode = "lines")
  p2 <- plotly::plot_ly(x = 1:10, y = 10:1, type = "scatter", mode = "lines")
  plots <- list(p1, p2)
  expect_identical(mappability_shade_track_plots(plots, NULL), plots)
  expect_identical(mappability_shade_track_plots(plots, list(regions = data.table(x0 = integer(), x1 = integer()))),
                   plots)
  shaded <- mappability_shade_track_plots(plots, list(regions = data.table(x0 = c(3L, 8L), x1 = c(4L, 9L))))
  sh <- shaded[[1]]$x$layout$shapes
  expect_length(sh, 2L)
  expect_identical(sh[[1]]$layer, "below")
  expect_identical(sh[[1]]$yref, "y domain")
  expect_identical(c(sh[[1]]$x0, sh[[1]]$x1), c(2.5, 4.5))
  merged <- fast_subplot_shared_x(shaded, nrows = 2, shareX = TRUE)
  yrefs <- vapply(merged$x$layout$shapes, `[[`, character(1), "yref")
  expect_identical(yrefs, c("y domain", "y domain", "y2 domain", "y2 domain"))
})

test_that("unique + all mappers: overlay off leaves plots untouched, on adds a grey area behind and widens y", {
  df <- ORFik::ORFik.template.experiment()[9:10, ]
  tx <- ORFik::loadRegion(df, "mrna")[1]
  cds <- ORFik::loadRegion(df, "cds")[1]
  reads <- ORFik::filepath(df[1, ], "bigwig")[[1]]
  reads_all <- ORFik::fimport(ORFik::filepath(df[1, ], "default"))
  reads_all$score <- reads_all$score * 5    # stands in for all mappers (>= unique everywhere)
  base <- multiOmicsPlot_ORFikExp(tx, df[1, ], cds, reads = reads)
  off <- multiOmicsPlot_ORFikExp(tx, df[1, ], cds, reads = reads, reads_all = NULL, mappability_shading = FALSE)
  base$x$cur_data <- off$x$cur_data <- NULL
  expect_identical(off$x$data, base$x$data)
  expect_identical(off$x$layout, base$x$layout)
  expect_false(any(vapply(base$x$data, function(t) identical(t$meta$rc_dual, "all_mappers"), logical(1))))

  on <- multiOmicsPlot_ORFikExp(tx, df[1, ], cds, reads = reads, reads_all = list(reads_all))
  is_dual <- vapply(on$x$data, function(t) identical(t$meta$rc_dual, "all_mappers"), logical(1))
  expect_identical(sum(is_dual), 1L)
  expect_identical(which(is_dual), 1L)                     # first trace = drawn behind frames
  dual <- on$x$data[[which(is_dual)]]
  expect_identical(dual$fill, "tozeroy")
  expect_identical(dual$yaxis, "y")
  expect_identical(length(on$x$data), length(base$x$data) + 1L)
  # default: y axis stays scaled to the unique mappers, local y zoom ignores the overlay
  expect_identical(on$x$layout$yaxis$range, base$x$layout$yaxis$range)
  expect_true(isTRUE(dual$meta$rc_y_ignore))
  expect_gt(max(unlist(dual$y)), on$x$layout$yaxis$range[2])
  # option "all": y axis widened to the all-mapper maximum
  old_opt <- options(RiboCrypt.dual_mapper_y = "all")
  on_all <- multiOmicsPlot_ORFikExp(tx, df[1, ], cds, reads = reads, reads_all = list(reads_all))
  options(old_opt)
  dual_all <- on_all$x$data[[1]]
  expect_false(isTRUE(dual_all$meta$rc_y_ignore))
  expect_gte(on_all$x$layout$yaxis$range[2], max(unlist(dual_all$y)))

  # profiles: frames summed per position; NULL libraries skipped
  prof <- browser_dual_mapper_profiles(tx, list(reads_all, NULL), 1L, "mean", "all", FALSE)
  expect_null(prof[[2]])
  expect_identical(names(prof[[1]]), c("position", "count"))
  expect_identical(nrow(prof[[1]]), unname(sum(width(tx))))
})

test_that("dual overlay downsamples long profiles and skips animate / heatmap tracks", {
  prof <- data.table(position = 1:20000, count = as.numeric(rep(c(0, 5), 10000)))
  pts <- browser_dual_mapper_points(prof, max_points = 4000L)
  expect_lte(length(pts$x), 4000L)
  expect_identical(max(pts$y), 5)
  p <- list(plotly::plot_ly(x = 1:3, y = 1:3, type = "scatter", mode = "lines"))
  expect_identical(browser_add_dual_mapper_traces(p, list(prof), frames_type = "animate"), p)
  expect_identical(browser_add_dual_mapper_traces(p, list(prof), frames_type = "heatmap"), p)
  expect_identical(browser_add_dual_mapper_traces(p, NULL), p)
  expect_identical(browser_add_dual_mapper_traces(p, list(NULL)), p)
})

test_that("store-backed shading reaches the exported plot function", {
  df <- ORFik::ORFik.template.experiment()[9, ]
  tx <- ORFik::loadRegion(df, "mrna")[1]
  cds <- ORFik::loadRegion(df, "cds")[1]
  reads <- ORFik::filepath(df, "bigwig")[[1]]
  ex <- unlist(tx, use.names = FALSE)
  st <- if (as.character(strand(ex))[1] == "-") 2L else 1L
  # whole transcript defined, first exon's first 20 nt non-unique (genomic coordinates)
  first <- ex[1]
  nu <- if (st == 1L) c(start(first), start(first) + 19L) else c(end(first) - 19L, end(first))
  dir <- write_shading_store(tempfile("rc_shade_tpl"),
                             exact_def = data.frame(start = start(ex), end = end(ex), strand = st),
                             exact_nu = data.frame(start = nu[1], end = nu[2], strand = st, n = NA_integer_),
                             seqlevel = as.character(seqnames(ex))[1])
  with_store_option(dir, {
    res <- multiOmicsPlot_ORFikExp(tx, df, cds, reads = reads, mappability_shading = TRUE)
    shapes <- Filter(function(s) identical(s$name, "rc_mappability_shading"), res$x$layout$shapes)
    expect_length(shapes, 1L)
    expect_identical(c(shapes[[1]]$x0, shapes[[1]]$x1), c(0.5, 20.5))
    expect_identical(shapes[[1]]$yref, "y domain")
    off <- multiOmicsPlot_ORFikExp(tx, df, cds, reads = reads, mappability_shading = FALSE)
    expect_length(Filter(function(s) identical(s$name, "rc_mappability_shading"), off$x$layout$shapes), 0L)
  })
})
