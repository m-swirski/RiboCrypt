jx <- function(start, end, strand = "+", type = "annotated", unique = 10L, multi = 0L, nlib = 3L, overhang = 20L,
               motif = 1L, seqnames = "1") {
  data.table::data.table(seqnames = seqnames, start = as.integer(start), end = as.integer(end), strand = strand,
    motif = as.integer(motif), annotated = type == "annotated", donor_annotated = type == "annotated",
    acceptor_annotated = type == "annotated", unique_reads = as.integer(unique), multi_reads = as.integer(multi),
    max_overhang = as.integer(overhang), n_libraries = as.integer(nlib), n_libraries_unique = as.integer(nlib),
    n_studies = 1L, type = factor(type, c("annotated", "novel_canonical", "novel_noncanonical")))
}
# shown transcript: exons 101-200, 301-400, 501-600 (display x 1..300)
pieces <- data.frame(start = c(101L, 301L, 501L), end = c(200L, 400L, 600L))

test_that("junction_to_tx_glyphs classifies stems, arcs, hooks and exits on the plus strand", {
  x <- jx(c(201, 201, 151, 201, 451, 701, 50,  411),
          c(300, 500, 350, 420, 500, 800, 120, 480))
  g <- junction_to_tx_glyphs(x, pieces, "+")
  expect_equal(g$glyph, c("stem", "arc", "arc", "hook", "hook_stem", "hidden", "exit", "hidden"))
  expect_equal(g$x0[1], 100.5)              # boundary between exon 1 and 2
  expect_equal(c(g$x0[2], g$x1[2]), c(100, 201))   # skipping exon 2: 200 -> x100, 601? no: 501 -> x201
  expect_equal(g$x1[4], 200.5)              # hook from exon-1 end into intron 2 (boundary exon 2 | exon 3)
  expect_equal(g$x0[5], 200.5)              # alternative donor inside intron 2, acceptor = exon-3 start
  expect_equal(g$side[7], -1L)              # upstream of the transcript: exits to the left
  expect_equal(g$other[7], 49)
})

test_that("minus strand mirrors the display", {
  x <- jx(c(201, 50, 601), c(300, 120, 900), strand = "-")
  g <- junction_to_tx_glyphs(x, pieces, "-")
  expect_equal(g$glyph, c("stem", "exit", "exit"))
  expect_equal(g$x0[1], 200.5)              # minus: exon 501-600 first, so exon-1|exon-2 boundary is at 200.5
  expect_equal(g$side[2:3], c(1L, -1L))     # genomic left = display right on the minus strand
  expect_equal(g$x0[2], 280)                # base 121: third displayed exon (x 201-300), 80 nt from its 3p end
})

test_that("genomic view (one piece) gives arcs and exits only", {
  g <- junction_to_tx_glyphs(jx(c(201, 201), c(300, 5000)), data.frame(start = 1L, end = 1000L), "+")
  expect_equal(g$glyph, c("arc", "exit"))
  expect_lte(g$x1[2], 1000)
})

test_that("filter presets, strand and relative floor", {
  x <- jx(start = 1:6 * 1000, end = 1:6 * 1000 + 100,
          strand = c("+", "+", "+", "-", "*", "+"),
          type = c("annotated", "novel_canonical", "novel_canonical", "annotated", "novel_noncanonical", "novel_canonical"),
          unique = c(400, 5, 2, 50, 20, 4), nlib = c(10, 3, 3, 10, 5, 1), overhang = c(30, 15, 15, 30, 20, 15),
          motif = c(1, 1, 1, 2, 0, 1))
  d <- junction_filter(x, "default", strand = "+")
  expect_equal(d$x$start, c(1000L, 2000L))   # novel 2 reads, minus strand, non-canonical, 1 library: hidden
  expect_equal(d$hidden, 4L)
  expect_equal(junction_filter(x, "strict", strand = "+")$x$start, 1000L)
  a <- junction_filter(x, "all", strand = "+")
  expect_true(5000L %in% a$x$start)          # undefined strand only with non-canonical on
  expect_false(4000L %in% a$x$start)
  expect_false(3000L %in% a$x$start)         # 2 unique < 1% of 400 (relative floor)
  co <- junction_filter(x, "default", source = "collection", strand = "+", n_runs = 4000L)
  expect_equal(co$x$start, 1000L)            # collection: libraries >= max(5, 0.5% of 4000 = 20)
})

test_that("cap keeps own stems and trace count does not grow with junction number", {
  set.seed(1)
  n <- 400
  st <- sort(sample(101:590, n, replace = TRUE))
  x <- jx(st, st + sample(5:300, n, replace = TRUE), type = "novel_canonical", unique = sample(1:500, n, TRUE))
  x <- rbind(jx(c(201, 401), c(300, 500), unique = 1L), x)
  g <- junction_to_tx_glyphs(x, pieces, "+")
  g <- g[g$glyph != "hidden"]
  s <- as.numeric(x$unique_reads[g$row])
  c40 <- junction_cap(g, s, 40L)
  expect_equal(nrow(c40), 40L)
  expect_equal(sum(c40$glyph == "stem"), 2L)
  t_small <- junction_traces(x, c40[1:3], s[match(c40$row[1:3], g$row)])
  t_big <- junction_traces(x, c40, s[match(c40$row, g$row)])
  expect_lte(length(t_big), 6L)
  expect_lte(length(t_small), 6L)
  expect_true(all(vapply(t_big, function(t) t$type, "") == "scatter"))
  expect_true(all(vapply(t_big, function(t) t$meta$rc_track, "") == "junctions"))
  heads <- t_big[[which(vapply(t_big, function(t) t$mode, "") == "markers")]]
  expect_length(heads$x, 40L)
})

test_that("indexed table: source folder, region read, panel; missing table gives NULL", {
  d <- withr::local_tempdir()
  x <- jx(c(10, 201, 450000, 201), c(900000, 300, 450100, 500), type = c("annotated", "annotated", "annotated", "novel_canonical"),
          unique = c(5, 100, 3, 20))
  x <- x[order(x$start)]
  x$seqnames <- factor(x$seqnames); x$strand <- factor(x$strand, c("+", "-", "*"))
  fst::write_fst(x, file.path(d, "junctions.fst"))
  idx <- data.table::data.table(seqnames = "1", bin = as.integer((x$start - 1) %/% 1e5), row = seq_len(nrow(x)), end = x$end)
  idx <- idx[, .(row_from = min(row), row_to = max(row), max_end = max(end)), by = .(seqnames, bin)]
  idx[, cummax_end := cummax(max_end)][, max_end := NULL]
  fst::write_fst(idx, file.path(d, "junctions_index.fst"))
  saveRDS(list(format_version = 1L, bin_size = 100000L, runs = c("R1", "R2")), file.path(d, "junctions_meta.rds"))
  withr::local_options(RiboCrypt.junction_dir = d)
  store <- junction_store_open(junction_source_dir(NULL))
  expect_equal(store$n_runs, 2L)
  expect_equal(nrow(junction_read_region(store, "chr1", 600000, 600001)), 1L)   # long intron from an earlier bin
  expect_equal(nrow(junction_read_region(store, "1", 250, 260)), 3L)
  expect_equal(nrow(junction_read_region(store, "2", 1, 1e6)), 0L)
  dr <- GenomicRanges::GRangesList(tx = GenomicRanges::GRanges("chr1", IRanges::IRanges(c(101, 301, 501), c(200, 400, 600)), "+"))
  p <- junction_track_panel(list(active = TRUE, source = "study", preset = "default"), NULL, dr)
  expect_s3_class(p, "plotly")
  expect_true(length(p$x$data) <= 6L)
  expect_null(junction_track_panel(NULL, NULL, dr))
  withr::local_options(RiboCrypt.junction_dir = file.path(d, "nope"))
  expect_null(junction_track_panel(list(active = TRUE, source = "study", preset = "default"), NULL, dr))
})

test_that("controller and hash are NULL when off", {
  expect_null(junction_controller(list(junction_track = FALSE)))
  expect_null(junction_track_hash(list()))
  expect_equal(junction_track_hash(list(junction_track = TRUE, junction_source = "collection", junction_preset = "strict")),
               "junctions:collection:strict")
})
