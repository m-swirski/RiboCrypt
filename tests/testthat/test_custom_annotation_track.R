library(GenomicRanges)
library(data.table)

test_that("lines_alpha draws one solid line per frame with a translucent fill", {
  profile <- data.table(position = rep(1:30, each = 1), frame = factor(rep(0:2, 10)), count = 1:30)
  p <- RiboCrypt:::singlePlot_select_plot_type(profile, TRUE, "R", NULL, numeric(), "lines_alpha", 1)
  b <- plotly::plotly_build(p)$x$data
  tr <- Filter(function(t) identical(t$meta$rc_track_style, "lines_alpha"), b)
  expect_length(tr, 3)
  expect_true(all(vapply(tr, function(t) identical(t$fill, "tozeroy"), logical(1))))
  expect_false(any(duplicated(vapply(tr, function(t) t$line$color, ""))))
  old <- options(RiboCrypt.lines_alpha = c(0.1, 0.5, 2))
  on.exit(options(old))
  expect_equal(RiboCrypt:::track_lines_alpha_fill_alpha(3), rep(0.18, 3))
  options(RiboCrypt.lines_alpha = c(0.1, 0.5, 0.9))
  expect_equal(RiboCrypt:::track_lines_alpha_fill_alpha(3), c(0.1, 0.5, 0.9))
  expect_true(grepl("lines_alpha", as.character(RiboCrypt:::frame_type_select(identity)), fixed = TRUE))
})

test_that("custom annotation parser keeps valid rows and reports bad ones", {
  txt <- "1-828 frame 0 ORF\n829..1,872 +1 ORF #1a9e3f\n\nfoo bar\n50-10 reversed\n# comment\n790 828"
  p <- RiboCrypt:::custom_annot_parse(txt, "tx")
  expect_equal(p$regions$start, c(1L, 829L, 790L))
  expect_equal(p$regions$end, c(828L, 1872L, 828L))
  expect_equal(p$regions$label, c("frame 0 ORF", "+1 ORF", ""))
  expect_equal(p$regions$color[2], "#1a9e3f")
  expect_length(p$bad, 2)
  # negative values only for CDS-relative coordinates
  expect_equal(RiboCrypt:::custom_annot_parse("-30--1 leader", "cds")$regions$start, -30L)
  expect_length(RiboCrypt:::custom_annot_parse("-30--1 leader", "tx")$bad, 1)
  g <- RiboCrypt:::custom_annot_parse("chrI:100-200 site", "genomic")$regions
  expect_equal(g$chr, "chrI"); expect_equal(g$start, 100L)
  expect_equal(nrow(RiboCrypt:::custom_annot_parse("", "tx")$regions), 0)
  expect_equal(nrow(RiboCrypt:::custom_annot_parse(NULL, "tx")$regions), 0)
})

test_that("custom annotation maps transcript, CDS and genomic coordinates to the display", {
  # minus-strand transcript: exons 1801-1900, 1401-1450, 1001-1100 (250 nt), CDS 1851-1050
  tx <- GRangesList(TXM = GRanges("1", IRanges(c(1801, 1401, 1001), c(1900, 1450, 1100)), "-"))
  cds <- GRangesList(TXM = GRanges("1", IRanges(c(1801, 1401, 1050), c(1851, 1450, 1100)), "-"))
  expect_equal(RiboCrypt:::custom_annot_cds_start_tx(tx[[1]], cds[[1]]), 50L)
  input <- list(custom_annot = TRUE, custom_annot_coords = "tx", tx = "TXM",
                custom_annot_regions = "1-100 exon1\n120-130 mid\n240-400 tail")
  ca <- RiboCrypt:::custom_annot_controller(input, tx, cds, notify = FALSE)
  cd <- RiboCrypt:::custom_annot_data(ca, tx["TXM"])
  expect_equal(cd$regions$x0, c(1, 120, 240)); expect_equal(cd$regions$x1, c(100, 130, 250))
  input$custom_annot_coords <- "cds"; input$custom_annot_regions <- "1-3 start codon\n-5--1 5' leader"
  ca <- RiboCrypt:::custom_annot_controller(input, tx, cds, notify = FALSE)
  cd <- RiboCrypt:::custom_annot_data(ca, tx["TXM"])
  expect_equal(cd$regions[label == "start codon", c(x0, x1)], c(50, 52))
  expect_equal(cd$regions[label == "5' leader", c(x0, x1)], c(45, 49))
  input$custom_annot_coords <- "genomic"; input$custom_annot_regions <- "1:1891-1900 g\n2:1-5 other chr"
  ca <- RiboCrypt:::custom_annot_controller(input, tx, cds, notify = FALSE)
  cd <- RiboCrypt:::custom_annot_data(ca, tx["TXM"])
  expect_equal(nrow(cd$regions), 1L); expect_equal(c(cd$regions$x0, cd$regions$x1), c(1, 10))
  p <- RiboCrypt:::custom_annot_track_panel(ca, tx["TXM"])
  expect_s3_class(p, "plotly")
  # overlapping regions get separate lanes
  input$custom_annot_coords <- "tx"; input$custom_annot_regions <- "1-100 a\n50-150 b\n200-210 c"
  cd <- RiboCrypt:::custom_annot_data(RiboCrypt:::custom_annot_controller(input, tx, cds, FALSE), tx["TXM"])
  expect_equal(cd$regions$lane, c(1L, 2L, 1L)); expect_equal(cd$n_lanes, 2L)
})

test_that("custom annotation is off by default, tolerates bad input and enters the cache key", {
  tx <- GRangesList(TXM = GRanges("1", IRanges(1001, 1100), "+"))
  expect_false(RiboCrypt:::custom_annot_controller(list(tx = "TXM"), tx)$active)
  bad <- list(custom_annot = TRUE, custom_annot_coords = "tx", tx = "TXM", custom_annot_regions = "nonsense\n5-1")
  ca <- RiboCrypt:::custom_annot_controller(bad, tx, notify = FALSE)
  expect_false(ca$active); expect_length(ca$bad, 2)
  expect_null(RiboCrypt:::custom_annot_track_panel(ca, tx))
  # out-of-view regions give no panel, not an error
  far <- list(custom_annot = TRUE, custom_annot_coords = "genomic", tx = "TXM", custom_annot_regions = "1:5000-6000 x")
  expect_null(RiboCrypt:::custom_annot_track_panel(RiboCrypt:::custom_annot_controller(far, tx, notify = FALSE), tx))
  expect_equal(RiboCrypt:::custom_annot_hash(list()), "")
  h1 <- RiboCrypt:::custom_annot_hash(list(custom_annot = TRUE, custom_annot_regions = "1-10 a"))
  h2 <- RiboCrypt:::custom_annot_hash(list(custom_annot = TRUE, custom_annot_regions = "1-11 a"))
  expect_false(identical(h1, h2))
})
