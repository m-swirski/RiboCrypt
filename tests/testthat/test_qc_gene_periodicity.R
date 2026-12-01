test_that("gene periodicity: frame shares and a 3-nt periodogram peak", {
  counts <- rep(c(10, 2, 1), 40)
  res <- qc_gene_periodicity(counts)
  expect_equal(res$frames$share, c(10, 2, 1) / 13)
  expect_equal(res$psites, sum(counts))
  expect_equal(res$spectrum$period[which.max(res$spectrum$amplitude)], 3)
  flat <- qc_gene_periodicity(rep(0, 30))
  expect_equal(nrow(flat$spectrum), 0L)
  expect_s3_class(qc_gene_periodicity_plot(res, "x"), "plotly")
})

test_that("gene ids resolve to the transcript with the longest CDS", {
  cds <- GenomicRanges::GRangesList(
    tx1 = GenomicRanges::GRanges("1", IRanges::IRanges(1, 30), "+"),
    tx2 = GenomicRanges::GRanges("1", IRanges::IRanges(1, 90), "+"),
    tx3 = GenomicRanges::GRanges("1", IRanges::IRanges(200, 260), "+"))
  sym <- data.table::data.table(ensembl_tx_name = c("tx1", "tx2", "tx3"), external_gene_name = c("GENEA", "GENEA", "GENEB"))
  expect_equal(qc_gene_transcript("genea", cds, sym), "tx2")
  expect_equal(qc_gene_transcript("tx3", cds, sym), "tx3")
  expect_null(qc_gene_transcript("nothing", cds, sym))
  expect_null(qc_gene_transcript(" ", cds, sym))
})
