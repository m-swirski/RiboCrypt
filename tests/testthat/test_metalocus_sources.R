context("Meta-loci sources: locus sets, uploads, cost, aggregation")
library(RiboCrypt)

# toy indexed collection: chromosome "1", 3,000 nt in one page; library L1 has 1 P-site per nt,
# L2 has 5 P-sites on every first nt of a codon from 1001 (frame), L3 is empty
metalocus_toy_index <- function() {
  dir <- tempfile("collection_tables_indexed")
  dir.create(dir)
  pos <- seq_len(3000)
  fwd <- data.frame(L1 = rep(1L, 3000), L2 = ifelse(pos >= 1001 & (pos - 1001) %% 3 == 0, 5L, 0L), L3 = 0L)
  fst::write_fst(fwd, file.path(dir, "coverage_1_part1_forward.fst"))
  fst::write_fst(fwd[rev(pos), ], file.path(dir, "coverage_1_part1_reverse.fst"))
  index <- data.frame(chr = "1", part = 1L, start = 1L, end = 3000L,
                      file_forward = file.path(dir, "coverage_1_part1_forward.fst"),
                      file_reverse = file.path(dir, "coverage_1_part1_reverse.fst"))
  fst::write_fst(index, file.path(dir, "coverage_index.fst"))
  file.path(dir, "coverage_index.fst")
}

toy_points <- function(pos, tx_names) {
  p <- GenomicRanges::GRanges("1", IRanges::IRanges(pos, width = 1), "+")
  names(p) <- tx_names
  p
}

metalocus_toy_tx <- function() {
  GenomicRanges::GRangesList(
    txA = GenomicRanges::GRanges("1", IRanges::IRanges(c(900, 1500), c(1200, 1800)), "+"),
    txB = GenomicRanges::GRanges("1", IRanges::IRanges(2000, 2600), "+"))
}

test_that("uploaded region lists are parsed and validated", {
  text <- c("# comment", "track name=x", "1\t999\t1100\tr1\t0\t+", "1:1001-1100:-", "txA:10-40", "ATF4",
            "chr2:5-1", "1:10-20", "what is this?", "")
  r <- metalocus_parse_regions(text)
  expect_equal(r$kind, c("genomic", "genomic", "transcript", "id", "transcript"))
  expect_equal(r$start[1:3], c(1000L, 1001L, 10L))
  expect_equal(r$strand[1:3], c("+", "-", "+"))
  inv <- attr(r, "invalid")
  expect_equal(inv$reason, c("invalid range", "unrecognised format"))
  expect_equal(inv$line, c(7L, 9L))
  expect_equal(metalocus_parse_regions("1:10-20")$kind, "transcript") # no strand: transcript coordinates
  expect_equal(attr(metalocus_parse_regions("1\t5\t10\tx\t0\t."), "invalid")$reason, "strand needed (+ or -)")
  expect_equal(metalocus_parse_regions("ENST00000337304:100-200")$kind, "transcript")
  expect_error(metalocus_parse_regions(rep("ATF4", 11), max_lines = 10))
})

test_that("anchor points and windows", {
  tx <- metalocus_toy_tx()
  orfs <- GenomicRanges::GRangesList(txA = GenomicRanges::GRanges("1", IRanges::IRanges(c(1001, 1500), c(1200, 1550)), "+"))
  start <- metalocus_anchor_points(orfs, "start")
  stop <- metalocus_anchor_points(orfs, "stop")
  expect_equal(BiocGenerics::start(start), 1001L)
  expect_equal(BiocGenerics::start(stop), 1548L)
  w <- metalocus_windows(c(start, stop), tx, c(-30L, 29L))
  expect_equal(ORFik::widthPerGroup(w, FALSE), c(60L, 60L))
  expect_equal(attr(w, "positions"), -30:29)
  # the stop window crosses no transcript end; a start 10 nt from the transcript start does
  w2 <- metalocus_windows(toy_points(910, "txA"), tx, c(-30L, 29L))
  expect_length(w2, 0L)
  expect_equal(attr(w2, "dropped"), 1L)
  # a window spanning the exon junction is spliced
  w3 <- metalocus_windows(toy_points(1190, "txA"), tx, c(-5L, 15L))
  expect_equal(length(w3[[1]]), 2L)
})

test_that("region points from genomic, transcript and id lines", {
  tx <- metalocus_toy_tx()
  cds <- GenomicRanges::GRangesList(txA = GenomicRanges::GRanges("1", IRanges::IRanges(1001, 1200), "+"))
  r <- metalocus_parse_regions(c("1:1001-1100:+", "1:1001-1100:-", "txA:200-260", "txB:5000-5100", "GENEA", "nope"))
  genes <- data.table::data.table(value = c("txA", "txB"), label = c("GENEA-ENSG0001", "GENEB-ENSG0002"))
  p <- metalocus_region_points(r, tx, cds, genes, "start")
  expect_equal(BiocGenerics::start(p$points), c(1001L, 1100L, 1099L, 1001L))
  expect_equal(p$genomic, c(TRUE, TRUE, FALSE, FALSE))
  expect_equal(p$unresolved$reason, c("beyond transcript end", "no coding transcript found"))
  ids <- metalocus_region_points(metalocus_parse_regions(c("ENSG0001", "GENEA-ENSG0001")), tx, cds, genes, "stop")
  expect_equal(BiocGenerics::start(ids$points), c(1198L, 1198L)) # first nt of the stop codon (1198-1200)
  w <- metalocus_point_windows(p$points, tx, c(-30L, 29L), p$genomic)
  expect_length(w, 4L)
  expect_true(all(ORFik::widthPerGroup(w, FALSE) == 60L))
  expect_equal(names(w)[3:4], c("1:971-1030:+", "1:1071-1130:-"))
})

test_that("codon motif hits are in frame and mapped to the genome", {
  cds <- GenomicRanges::GRangesList(txA = GenomicRanges::GRanges("1", IRanges::IRanges(c(1001, 1500), c(1010, 1504)), "+"))
  seq <- "ATGCCACCGTTCCAA" # codons ATG CCA CCG TTC CAA: CCA at 4, CCG at 7
  p <- metalocus_codon_points(cds, seq, c("CCA", "ccg"))
  expect_equal(BiocGenerics::start(p), c(1004L, 1007L))
  expect_equal(names(p), c("txA", "txA"))
  expect_length(metalocus_codon_points(cds, seq, "GGG"), 0L)
  expect_error(metalocus_codon_points(cds, seq, "CC"))
})

test_that("cost check and evenly spread sampling", {
  ok <- metalocus_cost(200, 300, cap = 1e5)
  expect_true(ok$ok)
  expect_match(ok$message, "200 loci x 300 libraries = 60,000")
  expect_equal(ok$seconds, 60000 * c(1.7e-4, 3e-3))
  expect_false(metalocus_cost(2000, 300, cap = 1e5)$ok)
  expect_false(metalocus_cost(0, 300)$ok)
  expect_equal(metalocus_sample(5, 10), 1:5)
  expect_equal(metalocus_sample(100, 3), c(1L, 50L, 100L))
  expect_equal(names(metalocus_annotation_choices(c("uORF", "dORF", NA, "uORF"))),
               c("Annotated CDS", "Predicted translons: dORF", "Predicted translons: uORF"))
  # an organism without a predicted translon table: the CDS class alone, no error
  expect_identical(metalocus_annotation_choices(character()), c(`Annotated CDS` = "CDS"))
  expect_identical(metalocus_annotation_choices(), c(`Annotated CDS` = "CDS"))
  expect_identical(metalocus_annotation_choices(c(NA, "")), c(`Annotated CDS` = "CDS"))
})

test_that("Meta-loci page carries the Download menu and the fairness badge slot", {
  html <- as.character(metalocus_ui("metalocus"))
  expect_match(html, 'id="metalocus-export-csv"', fixed = TRUE)
  expect_match(html, 'id="metalocus-fairness"', fixed = TRUE)
})

test_that("aggregation over loci gives per-library and per-locus sums", {
  index <- metalocus_toy_index()
  tx <- metalocus_toy_tx()
  points <- toy_points(c(1001, 1601, 2201), c("txA", "txA", "txB"))
  w <- metalocus_windows(points, tx, c(-6L, 5L))
  groups <- data.table::data.table(Run = c("L1", "L2", "L3"), group = factor(c("g1", "g2", "g2")))
  agg <- metalocus_aggregate(w, index, groups, chunk = 2L)
  expect_equal(dim(agg$counts), c(3L, 12L))
  expect_equal(unname(agg$counts["L1", ]), rep(3, 12))
  expect_equal(unname(agg$counts["L2", c("0", "3")]), c(15, 15))
  expect_equal(unname(agg$counts["L2", "1"]), 0)
  expect_equal(dim(agg$loci), c(3L, 12L, 2L))
  expect_equal(agg$locus_ids, c("txA", "txA", "txB"))
  rows <- metalocus_loci_rows(agg, "g2", "raw")
  expect_equal(nrow(rows$values), 3L)
  rows_all <- metalocus_loci_rows(agg, NULL, "share")
  expect_equal(unname(rowSums(rows_all$values)), rep(1, 3))
  expect_equal(metalocus_clicked_locus(list(y = 1), rows_all, 1500L), rownames(rows_all$values)[1])
  expect_null(metalocus_clicked_locus(list(y = NA), rows_all, 1500L))
  res <- metalocus_view(agg$counts, groups, "share", "anchor", "TIS", 1)
  expect_equal(rownames(res$counts), c("L1", "L2"))
  expect_equal(unname(res$peak["L1"]), 1)
})
