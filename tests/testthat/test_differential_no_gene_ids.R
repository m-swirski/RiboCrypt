test_that("differential_gene_rows works with a gene table without gene ids (0 x 0)", {
  ids <- c("tx1", "tx2", "tx3")
  d <- RiboCrypt:::differential_gene_rows(ids, c(5, 10, 1), data.table::data.table())
  expect_equal(nrow(d), 3L)
  expect_equal(d$gene_id, d$id)
  expect_equal(d$gene, d$id)
})

test_that("differential_txlengths_tx2gene maps transcripts to genes from the txLengths cache", {
  ref <- tempfile("ref"); dir.create(file.path(ref, "ORFik_optimized"), recursive = TRUE)
  expect_equal(nrow(RiboCrypt:::differential_txlengths_tx2gene(ref)), 0L)
  fst::write_fst(data.frame(tx_name = c("t1", "t2", "t3"), gene_id = c("g1", "g1", "g2"), cds_len = 1:3),
                 file.path(ref, "ORFik_optimized", "x_txLengths.fst"))
  m <- RiboCrypt:::differential_txlengths_tx2gene(ref)
  expect_equal(m$ensembl_gene_id, c("g1", "g1", "g2"))
  d <- RiboCrypt:::differential_gene_rows(c("t1", "t2", "t3"), c(1, 9, 3), m)
  expect_equal(sort(d$id), c("t2", "t3"))  # one transcript per gene, the highest-count one
})

test_that("differential_result_table keeps the id column when no gene passes the filter", {
  t0 <- RiboCrypt:::differential_result_table(NULL, numeric(0), numeric(0))
  expect_true("id" %in% names(t0))
  expect_equal(nrow(t0), 0L)
  m <- matrix(c(1L, 2L, 3L, 1L), 2, dimnames = list(c("a", "b"), c("r1", "r2")))
  e <- RiboCrypt:::differential_effect_only(m, "r1", "r2", c(r1 = 1, r2 = 1), min_count = 10L)
  expect_equal(nrow(e), 0L)
  expect_true(all(c("id", "lfc") %in% names(e)))
  # a 0-row modality result merges with a non-empty one (no-replicate ratio path)
  j <- merge(e[, .(id, b = lfc)], data.table::data.table(id = "a", a = 1), by = "id")
  expect_equal(nrow(j), 0L)
})
