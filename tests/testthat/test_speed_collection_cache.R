# App v2 phase 3 speed budget: collection coverage reads shared by sessions.

test_that("a collection read is done once per file, ranges and columns and returns equal copies", {
  dir <- withr::local_tempdir()
  path <- file.path(dir, "table.fst")
  dt <- data.table::data.table(SRR1 = c(1L, 0L, 3L), SRR2 = c(0L, 2L, 5L))
  fst::write_fst(dt, path)
  withr::local_options(RiboCrypt.collection_cache_mb = 16)
  .rc_collection_cache$store <- NULL
  a <- load_collection(path, grl = NULL)
  expect_equal(as.data.frame(a), as.data.frame(dt))
  expect_equal(collection_read_store()$size(), 1L)
  # second read: from the store, even when the file is gone (not re-read) ...
  key <- collection_read_key(path, NULL, NULL)
  file.rename(path, paste0(path, ".away"))
  expect_true(collection_read_store()$exists(key))
  file.rename(paste0(path, ".away"), path)
  b <- load_collection(path, grl = NULL)
  expect_equal(a, b)
  # ... and a caller changing its copy by reference does not change the stored table
  b[, SRR1 := 99L]
  expect_equal(load_collection(path, grl = NULL)$SRR1, c(1L, 0L, 3L))
  # a rewritten file (new modification time) is read again
  Sys.sleep(1.1)
  fst::write_fst(data.table::data.table(SRR1 = 7L, SRR2 = 8L), path)
  expect_equal(load_collection(path, grl = NULL)$SRR1, 7L)
  expect_false(identical(collection_read_key(path, NULL, NULL), key))
})

test_that("keys separate ranges and columns; the option switches the store off", {
  dir <- withr::local_tempdir()
  path <- file.path(dir, "t.fst"); fst::write_fst(data.table::data.table(a = 1L), path)
  g1 <- GenomicRanges::GRangesList(tx1 = GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 10), "+"))
  g2 <- GenomicRanges::GRangesList(tx1 = GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 11), "+"))
  expect_identical(collection_read_key(path, g1, "a"), collection_read_key(path, g1, "a"))
  expect_false(identical(collection_read_key(path, g1, "a"), collection_read_key(path, g2, "a")))
  expect_false(identical(collection_read_key(path, g1, "a"), collection_read_key(path, g1, c("a", "b"))))
  expect_false(identical(collection_read_key(path, g1, "a"), collection_read_key(path, NULL, "a")))
  withr::local_options(RiboCrypt.collection_cache_mb = 0)
  expect_null(collection_read_store())
  expect_equal(load_collection(path, grl = NULL)$a, 1L)
})
