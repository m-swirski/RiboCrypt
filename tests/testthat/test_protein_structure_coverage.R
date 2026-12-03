# Protein structure click: per-residue coverage from every read container the browser uses.
# Regression (2026-12-03): selection / collection browsers keep a coverage matrix, and
# `reads[[1]]` of it (a number) reached coveragePerTiling(): "unable to find an inherited
# method for function 'mcols' for signature x = 'numeric'".

locus_plus <- GenomicRanges::GRangesList(TX1 = GenomicRanges::GRanges(
  "chr1", IRanges::IRanges(c(101, 201), c(110, 220)), "+"))
cds_plus <- GenomicRanges::GRangesList(TX1 = GenomicRanges::GRanges(
  "chr1", IRanges::IRanges(c(104, 201), c(110, 211)), "+"))   # 7 + 11 = 18 nt = 6 codons

test_that("matrix reads (selection / collection browsers) colour a clicked CDS", {
  # 30 nt locus, 2 tracks; per-nt total = position index
  mat <- cbind(a = seq_len(30), b = numeric(30))
  controls <- list(reads = mat, display_region = locus_plus, customRegions = GenomicRanges::GRangesList(),
                   extendLeaders = 0, extendTrailers = 0)
  res <- getCoverageProtein(controls, cds_plus, "TX1", FALSE, "browser")
  # CDS nt 1 = locus nt 4; codon starts every 3 nt of the CDS: locus 4,7,10,13,16,19
  expect_equal(res, c(4, 7, 10, 13, 16, 19))
})

test_that("matrix rows follow the leader / trailer extension of the displayed locus", {
  mat <- cbind(seq_len(35))   # 5 nt leader extension + 30 nt locus
  controls <- list(reads = mat, display_region = locus_plus, customRegions = GenomicRanges::GRangesList(),
                   extendLeaders = 5, extendTrailers = 0)
  res <- getCoverageProtein(controls, cds_plus, "TX1", FALSE, "browser")
  expect_equal(res, c(4, 7, 10, 13, 16, 19) + 5)
})

test_that("minus strand regions map 5' -> 3'", {
  locus <- GenomicRanges::GRangesList(TX2 = GenomicRanges::GRanges("chr1", IRanges::IRanges(101, 130), "-"))
  cds <- GenomicRanges::GRangesList(TX2 = GenomicRanges::GRanges("chr1", IRanges::IRanges(110, 127), "-"))
  controls <- list(reads = cbind(seq_len(30)), display_region = locus,
                   customRegions = GenomicRanges::GRangesList(), extendLeaders = 0, extendTrailers = 0)
  # tx nt 1 = 130, so CDS 5' end (127) = locus nt 4
  expect_equal(getCoverageProtein(controls, cds, "TX2", FALSE, "browser"), c(4, 7, 10, 13, 16, 19))
})

test_that("a coverage matrix that does not match the locus, or an unknown region, gives a flat profile", {
  controls <- list(reads = cbind(seq_len(12)), display_region = locus_plus,
                   customRegions = GenomicRanges::GRangesList(), extendLeaders = 0, extendTrailers = 0)
  expect_true(all(getCoverageProtein(controls, cds_plus, "TX1", FALSE, "browser") == 1))
  controls$reads <- cbind(seq_len(30))
  expect_true(all(getCoverageProtein(controls, cds_plus, "NOT_A_CDS", FALSE, "browser") == 1))
})

test_that("GRanges reads (experiment browser) still work, also as a list", {
  reads <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(104, 107, 107), width = 1), "+", score = c(2, 1, 1))
  controls <- list(reads = list(reads), customRegions = GenomicRanges::GRangesList())
  res <- getCoverageProtein(controls, cds_plus, "TX1", FALSE, "browser")
  expect_equal(res[1:2], c(2, 2))
  expect_equal(length(res), 6)
})
