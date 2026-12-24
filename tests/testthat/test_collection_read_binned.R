test_that("collection_read_binned() gives the count matrix of collection_count_matrix() and the full path exactly", {
  root <- tempfile("rc-binned-"); dir.create(root); on.exit(unlink(root, recursive = TRUE))
  set.seed(42)
  n_pos <- 400L; n_col <- 37L
  cols <- sprintf("SRR%05d", seq_len(n_col))
  page <- as.data.frame(matrix(as.integer(rpois(n_pos * n_col, 0.3) * (runif(n_pos * n_col) < 0.4)), nrow = n_pos,
                               dimnames = list(NULL, cols)))
  page[[cols[5]]] <- 0L  # an empty library
  fst::write_fst(page, file.path(root, "p1_forward.fst")); fst::write_fst(page[n_pos:1, ], file.path(root, "p1_reverse.fst"))
  index <- data.table::data.table(chr = "1", start = 1L, end = n_pos,
    file_forward = file.path(root, "p1_forward.fst"), file_reverse = file.path(root, "p1_reverse.fst"))
  path <- file.path(root, "coverage_index.fst"); fst::write_fst(index, path)
  ex <- IRanges::IRanges(c(3, 60, 150, 310), c(40, 120, 290, 395))
  for (strand in c("+", "-")) {
    grl <- GenomicRanges::GRangesList(tx = GenomicRanges::GRanges("1", ex, strand))
    attr(path, "range") <- grl
    n <- sum(BiocGenerics::width(ex))
    phase <- (seq_len(n) - 1L) %% 3L
    runs_all <- c(rev(cols)[-(1:3)], "SRR_NOT_IN_PAGE")  # drops 3 columns, order differs from the file
    for (cfg in list(list(norm = "max", kmer = 9L, min = 15, frame = FALSE, fp = NULL, cols = NULL),
                     list(norm = "zscore", kmer = 1L, min = 0, frame = FALSE, fp = NULL, cols = NULL),
                     list(norm = "region_share", kmer = 9L, min = 1, frame = TRUE, fp = phase, cols = NULL),
                     list(norm = "none", kmer = 6L, min = 0, frame = TRUE, fp = NULL, cols = NULL),
                     list(norm = "max", kmer = 20L, min = 5, frame = FALSE, fp = NULL, cols = rev(cols)[1:20]))) {
      runs <- if (is.null(cfg$cols)) runs_all else cfg$cols
      read <- RiboCrypt:::load_collection_read(path, grl, cfg$cols)
      keep <- intersect(colnames(read), runs)
      ref <- RiboCrypt:::collection_count_matrix(read, keep, cfg$min, cfg$kmer, cfg$frame, cfg$fp)
      full <- as.matrix(read)
      full <- RiboCrypt:::subset_collection_columns(full, keep)
      full <- RiboCrypt:::filter_collection_on_count(full, cfg$min)
      want <- RiboCrypt:::normalize_collection(full, cfg$norm, NULL, cfg$kmer, split_by_frame = cfg$frame, frame_phase = cfg$fp)
      for (block in c(1L, 7L, 100L)) {
        lab <- paste(strand, cfg$norm, cfg$kmer, cfg$frame, block)
        b <- RiboCrypt:::collection_read_binned(path, cfg$cols, runs, cfg$min, cfg$kmer, cfg$frame, cfg$fp,
                                                min_cells = 0, block = block)
        expect_false(is.null(b))
        expect_identical(b$intersect, keep, label = lab)
        expect_identical(b$table, ref, label = lab)
        got <- RiboCrypt:::normalize_collection(b$table, cfg$norm, NULL, cfg$kmer, split_by_frame = cfg$frame,
                                                frame_phase = cfg$fp)
        expect_identical(got, want, label = lab)
      }
    }
    # below the size threshold: the full path
    expect_null(RiboCrypt:::collection_read_binned(path, NULL, cols, 0, 9L, min_cells = Inf))
    expect_error(RiboCrypt:::collection_read_binned(path, NULL, cols, 1e9, 9L, min_cells = 0, block = 7L),
                 class = "rc_min_count_empty")
  }
})
