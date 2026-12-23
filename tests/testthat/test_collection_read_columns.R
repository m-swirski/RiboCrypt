test_that("load_collection_read: wide reads return the requested columns, skipping the copy when they are all columns in order", {
  root <- tempfile("rc-colread-"); dir.create(root); on.exit(unlink(root, recursive = TRUE))
  n_col <- 3005L
  cols <- sprintf("SRR%05d", seq_len(n_col))
  page <- as.data.frame(matrix(seq_len(20L * n_col), nrow = 20L, dimnames = list(NULL, cols)))
  fst::write_fst(page, file.path(root, "p1_forward.fst")); fst::write_fst(page[20:1, ], file.path(root, "p1_reverse.fst"))
  index <- data.table::data.table(chr = "1", start = 1L, end = 20L,
    file_forward = file.path(root, "p1_forward.fst"), file_reverse = file.path(root, "p1_reverse.fst"))
  path <- file.path(root, "coverage_index.fst"); fst::write_fst(index, path)
  grl <- GenomicRanges::GRangesList(tx = GenomicRanges::GRanges("1", IRanges::IRanges(c(3, 10), c(5, 12)), "+"))
  all_in_order <- RiboCrypt:::load_collection_read(path, grl, cols)
  expect_identical(names(all_in_order), cols)
  expect_identical(all_in_order[[cols[3001]]], page[[cols[3001]]][c(3:5, 10:12)])
  shuffled <- rev(cols)
  x <- RiboCrypt:::load_collection_read(path, grl, shuffled)
  expect_identical(names(x), shuffled)
  expect_identical(as.list(x), as.list(all_in_order)[shuffled])
  sub <- cols[-1]
  y <- RiboCrypt:::load_collection_read(path, grl, sub)
  expect_identical(names(y), sub)
  expect_true(data.table::is.data.table(all_in_order))
})
