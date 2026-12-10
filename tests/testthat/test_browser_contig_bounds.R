test_that("browser display flanks stay within short contigs on both strands", {
  si <- GenomeInfoDb::Seqinfo(c("linear", "Chromosome", "unknown"),
                            c(16L, 16L, NA_integer_), c(FALSE, TRUE, NA))
  for (contig in c("linear", "Chromosome")) {
    for (direction in c("+", "-")) {
      info <- if (contig == "Chromosome") si[contig] else si
      tx <- GenomicRanges::GRangesList(tx = GenomicRanges::GRanges(
        contig, IRanges::IRanges(5L, 16L), direction, seqinfo = info
      ))
      result <- annotation_controller(NULL, tx, tx, leader_extension = 300,
                                      trailer_extension = 300, viewMode = "tx")$display_range
      expect_identical(start(result[[1L]]), 1L)
      expect_identical(end(result[[1L]]), 16L)
      expect_identical(as.character(strand(result[[1L]])), direction)
      expect_identical(seqinfo(result), info)
    }
  }
})

test_that("explicit browser regions retain the selected contig length", {
  si <- GenomeInfoDb::Seqinfo("chr1", 16L, FALSE)
  tx <- GenomicRanges::GRangesList(tx = GenomicRanges::GRanges("chr1", IRanges::IRanges(5, 10), "+", seqinfo = si))
  region <- genomic_string_to_grl("chr1:5-10:+", tx, viewMode = FALSE,
                                  extendLeaders = 0, extendTrailers = 20)
  result <- annotation_controller(NULL, region, tx, leader_extension = 0,
                                  trailer_extension = 20, viewMode = "tx")$display_range
  expect_identical(end(result[[1L]]), 16L)
})

test_that("dynamic display uses the actual width of a clamped locus", {
  si <- GenomeInfoDb::Seqinfo("chr1", 16L, TRUE)
  tx <- GenomicRanges::GRangesList(tx = GenomicRanges::GRanges("chr1", IRanges::IRanges(5, 10), "+", seqinfo = si))
  input <- list(display_mode = "dynamic", extendLeaders = 300, extendTrailers = 300)
  settings <- browser_dynamic_settings(input, tx, numeric())
  expect_equal(settings$range, c(1, 16))
  expect_identical(settings$type, "columns")
})

test_that("browser display can obtain missing contig lengths from the experiment", {
  df <- ORFik::ORFik.template.experiment()[9L, ]
  si <- seqinfo(df)
  contig <- GenomeInfoDb::seqlevels(si)[1L]
  limit <- unname(GenomeInfoDb::seqlengths(si)[contig])
  tx <- GenomicRanges::GRangesList(tx = GenomicRanges::GRanges(contig, IRanges::IRanges(limit - 2L, limit), "+"))
  result <- annotation_controller(df, tx, tx, leader_extension = 0,
                                  trailer_extension = 300, viewMode = "tx")$display_range
  expect_identical(end(result[[1L]]), limit)
})
