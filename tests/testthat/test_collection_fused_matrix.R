# collection_count_matrix() + normalize_collection(order =) give the same table as the old
# as.matrix -> column subset -> count filter -> sweep / scale -> reorder chain (perf/lt-a4, 2026-12-24)
library(data.table)

old_chain <- function(read, columns, min_count, normalization, sizes, kmer, split, phase, ord_fun) {
  tab <- RiboCrypt:::subset_collection_columns(as.matrix(read), columns)
  tab <- RiboCrypt:::filter_collection_on_count(tab, min_count)
  mat <- tab
  setattr(tab, "summary_cov", RiboCrypt:::summary_track(mat))
  setattr(tab, "lib_sizes", sizes)
  ratio <- if (isTRUE(split)) { if (kmer > 1L && nrow(mat) > kmer) ceiling(kmer / 3) else 1L } else kmer
  setattr(tab, "ratio", ratio); setattr(tab, "split_by_frame", isTRUE(split))
  if (isTRUE(split) && !is.null(phase) && length(phase) == nrow(mat)) setattr(tab, "frame_reference", "CDS") else phase <- NULL
  if (kmer > 1) mat <- RiboCrypt:::multiSampleBinRows(mat, kmer, split, phase)
  if (!is.null(phase)) {
    if (kmer > 1L && length(phase) > kmer) {
      setattr(tab, "frame_cell_present", attr(mat, "frame_cell_present")); phase <- (seq_len(nrow(mat)) - 1L) %% 3L
    }
    setattr(tab, "frame_phase", phase)
  }
  setattr(tab, "normalization", normalization)
  attrs <- RiboCrypt:::collection_user_attributes(tab)
  mat <- switch(normalization,
    region_share = sweep(mat, 2L, colSums(mat) / 1e6, "/"),
    max = sweep(mat, 2L, matrixStats::colMaxs(mat), "/"),
    zscore = scale(mat, center = TRUE, scale = TRUE),
    cpm = sweep(mat, 2L, sizes[colnames(mat)] / 1e6, "/"),
    none = mat)
  mat[is.na(mat)] <- 0L
  attr(mat, "scaled:center") <- attr(mat, "scaled:scale") <- NULL
  if (normalization != "zscore") mat <- log(mat + 1L)
  mat <- RiboCrypt:::set_collection_user_attributes(mat, attrs)
  RiboCrypt:::subset_collection_columns(mat, ord_fun(colnames(mat)))
}

test_that("fused count matrix and in-place normalisation equal the old chain", {
  set.seed(3)
  n <- 61L; libs <- paste0("SRR", 1:23)
  read <- as.data.table(setNames(lapply(libs, function(l) rpois(n, sample(c(0, 0.2, 3), 1))), libs))
  read[["SRR5"]] <- 0L                                  # empty library: 0 / 0 -> 0
  columns <- rev(libs[-2])
  sizes <- setNames(runif(length(libs), 1e5, 1e6), libs)
  phase <- (seq_len(n) - 1L) %% 3L
  ord_fun <- function(cn) rev(seq_along(cn))
  for (norm in c("max", "region_share", "zscore", "cpm", "none")) for (kmer in c(1L, 9L)) for (split in c(FALSE, TRUE)) {
    for (mc in c(0, 5)) {
      new <- RiboCrypt:::collection_count_matrix(read, columns, mc, kmer, split, if (split) phase, block_cells = 100)
      new <- RiboCrypt:::normalize_collection(new, norm, sizes, kmer, split_by_frame = split,
                                              frame_phase = if (split) phase, order = ord_fun(colnames(new)))
      old <- old_chain(read, columns, mc, norm, sizes, kmer, split, if (split) phase, ord_fun)
      expect_identical(new, old, info = paste(norm, kmer, split, mc))
    }
  }
})

test_that("the fused read is not used for NA counts and never changes the read", {
  read <- data.table(A = c(1L, NA, 3L), B = 1:3)
  expect_null(RiboCrypt:::collection_count_matrix(read, c("A", "B"), 0))
  read <- data.table(A = 1:30, B = 30:1)
  before <- copy(read)
  m <- RiboCrypt:::collection_count_matrix(read, c("B", "A"), 0, kmer = 4L, block_cells = 30)
  expect_identical(read, before)
  expect_identical(colnames(m), c("B", "A"))
  expect_identical(attr(m, "rc_prebinned")$row_sums, rowSums(as.matrix(read)))
})
