# Megabrowser normalisation modes and CPM library sizes (TPM_REVIEW.md, 2026-12-01).

test_that("collection_cpm divides each library by its own Run-named size", {
  mat <- matrix(10, 3, 3, dimnames = list(NULL, c("L1", "L2", "L3")))
  sizes <- c(L3 = 4e6, L1 = 1e6, L2 = 2e6)        # names in a different order than the columns
  out <- RiboCrypt:::collection_cpm(mat, sizes)
  expected <- matrix(rep(c(10, 5, 2.5), each = 3), 3, dimnames = dimnames(mat))
  expect_equal(out, expected)
  # 4 positions x 3 libraries: no diagonal stripes from recycling
  mat4 <- matrix(c(1:4, 1:4 * 2, 1:4 * 3), 4, dimnames = list(NULL, c("L1", "L2", "L3")))
  out4 <- RiboCrypt:::collection_cpm(mat4, sizes)
  for (j in colnames(mat4)) expect_equal(out4[, j], mat4[, j] / sizes[[j]] * 1e6)
  # extra sizes for libraries not displayed are ignored
  expect_equal(RiboCrypt:::collection_cpm(mat, c(sizes, L9 = 1)), expected)
  # integer input does not overflow
  big <- matrix(3e6L, 1, 1, dimnames = list(NULL, "L1"))
  expect_equal(unname(RiboCrypt:::collection_cpm(big, c(L1 = 1e6))[1, 1]), 3e6)
})

test_that("collection_cpm stops on missing, NA, zero, unnamed or duplicated sizes", {
  mat <- matrix(1, 2, 2, dimnames = list(NULL, c("SRR1", "SRR2")))
  expect_error(RiboCrypt:::collection_cpm(mat, c(SRR1 = 1e6)), "SRR2")
  expect_error(RiboCrypt:::collection_cpm(mat, c(SRR1 = 1e6, SRR2 = NA)), "SRR2")
  expect_error(RiboCrypt:::collection_cpm(mat, c(SRR1 = 0, SRR2 = 1)), "SRR1")
  expect_error(RiboCrypt:::collection_cpm(mat, c(1e6, 1e6)), "named by Run")
  expect_error(RiboCrypt:::collection_cpm(mat, NULL), "named by Run")
  expect_error(RiboCrypt:::collection_cpm(mat, c(SRR1 = 1, SRR1 = 2, SRR2 = 3)), "duplicated")
  expect_error(RiboCrypt:::collection_cpm(unname(mat), c(SRR1 = 1, SRR2 = 1)), "column names")
})

test_that("collection_lib_sizes accepts Run-keyed files and rejects label-keyed ones", {
  dir <- withr::local_tempdir()
  run_file <- file.path(dir, "libSizes_gene_mrna.rds")
  saveRDS(c(SRR1 = 100, SRR2 = 200), run_file)
  expect_equal(RiboCrypt:::collection_lib_sizes(run_file, c("SRR1", "SRR2", "SRR3")), c(SRR1 = 100, SRR2 = 200))
  label_file <- file.path(dir, "totalCounts_mrna.rds")
  saveRDS(c(RFP_r1 = 100, RFP_r1 = 200), label_file)          # study labels, duplicated
  expect_error(RiboCrypt:::collection_lib_sizes(label_file, c("SRR1", "SRR2")), "not keyed by Run")
  saveRDS(c(RFP_r1 = 100, RFP_r2 = 200), label_file)          # unique labels, still not Runs
  expect_error(RiboCrypt:::collection_lib_sizes(label_file, c("SRR1", "SRR2")), "not keyed by Run")
  saveRDS(c(100, 200), label_file)
  expect_error(RiboCrypt:::collection_lib_sizes(label_file), "not keyed by Run")
  expect_error(RiboCrypt:::collection_lib_sizes(file.path(dir, "none.rds")), "No library-size file")
})

test_that("collection_lib_sizes_file prefers the gene-level total", {
  dir <- withr::local_tempdir()
  testthat::local_mocked_bindings(QCfolder = function(...) dir, .package = "RiboCrypt")
  expect_null(RiboCrypt:::collection_lib_sizes_file(NULL))
  saveRDS(c(SRR1 = 1), file.path(dir, "totalCounts_mrna.rds"))
  expect_equal(basename(RiboCrypt:::collection_lib_sizes_file(NULL)), "totalCounts_mrna.rds")
  saveRDS(c(SRR1 = 1), file.path(dir, "libSizes_gene_mrna.rds"))
  expect_equal(basename(RiboCrypt:::collection_lib_sizes_file(NULL)), "libSizes_gene_mrna.rds")
})

test_that("normalisation modes: depth invariance, CPM and raw counts", {
  base <- c(0, 2, 8, 4, 1, 0)
  mat <- cbind(SRR1 = base, SRR2 = base * 10)          # same shape, 10x depth
  sizes <- c(SRR1 = 1e6, SRR2 = 1e6)
  norm <- function(mode, ...) unclass(RiboCrypt:::normalize_collection(mat, mode, sizes, ...))
  for (mode in c("max", "region_share", "zscore")) {
    v <- norm(mode)
    expect_equal(v[, "SRR1"], v[, "SRR2"], info = mode)
  }
  none <- norm("none", add_logscore = FALSE)
  expect_equal(as.numeric(none[, "SRR2"]), as.numeric(none[, "SRR1"]) * 10)
  cpm <- norm("cpm", add_logscore = FALSE)
  expect_equal(as.numeric(cpm[, "SRR2"]), base * 10)          # 10x reads, same size -> 10x CPM
  expect_equal(norm("region_share", add_logscore = FALSE)[, "SRR1"], base / sum(base) * 1e6)
  expect_equal(norm("max")[, "SRR1"], log(base / max(base) + 1))
  expect_identical(attr(RiboCrypt:::normalize_collection(mat, "cpm", sizes), "normalization"), "cpm")
})

test_that("old mode names give the same result as the new names", {
  mat <- cbind(SRR1 = c(1, 5, 2), SRR2 = c(0, 3, 9))
  sizes <- c(SRR2 = 2e6, SRR1 = 1e6)
  aliases <- RiboCrypt:::megabrowser_normalization_aliases()
  for (old in names(aliases)) {
    expect_equal(unclass(RiboCrypt:::normalize_collection(mat, old, sizes)),
                 unclass(RiboCrypt:::normalize_collection(mat, aliases[[old]], sizes)), info = old)
  }
  expect_identical(RiboCrypt:::megabrowser_normalization_value(NULL), "max")
  expect_identical(RiboCrypt:::megabrowser_normalization_value("tpm"), "cpm")
  expect_error(RiboCrypt:::megabrowser_normalization_value("rpkm"), "Invalid normalization")
  expect_true(all(c("max", "region_share", "cpm", "zscore", "none") %in% RiboCrypt:::normalizations("metabrowser")))
  expect_identical(RiboCrypt:::megabrowser_enrichment_term_value("Other gene tpm bins"), "Other gene expression bins")
})

test_that("z-score has no log step, stays finite and works with kmeans", {
  set.seed(1)
  mat <- matrix(rpois(200, 50), 20, dimnames = list(NULL, paste0("SRR", 1:10)))   # dense, few zeros
  z <- RiboCrypt:::normalize_collection(mat, "zscore")
  expect_true(all(is.finite(z)))
  expect_true(any(z < -1))                                  # log(z + 1) would have given NaN here
  expect_equal(unname(colMeans(unclass(z))), rep(0, 10), tolerance = 1e-12)
  expect_silent(stats::kmeans(t(unclass(z)), 2))
  expect_null(attr(z, "scaled:center"))
})

test_that("count filtering does not change the values of the kept libraries", {
  mat <- cbind(SRR1 = c(1, 5, 2), SRR2 = c(0, 1, 0), SRR3 = c(4, 4, 4))
  sizes <- c(SRR1 = 1e6, SRR2 = 2e6, SRR3 = 3e6)
  full <- RiboCrypt:::normalize_collection(mat, "cpm", sizes)
  kept <- RiboCrypt:::filter_collection_on_count(mat, min_count = 5)
  expect_equal(colnames(kept), c("SRR1", "SRR3"))
  filtered <- RiboCrypt:::normalize_collection(kept, "cpm", sizes)
  expect_equal(unclass(filtered)[, c("SRR1", "SRR3")], unclass(full)[, c("SRR1", "SRR3")], ignore_attr = TRUE)
})

test_that("sort by other gene uses the gene total per library size", {
  other <- cbind(SRR1 = c(100, 0, 0, 0), SRR2 = c(25, 25, 25, 25), SRR3 = c(10, 10, 0, 0))
  sizes <- c(SRR1 = 1e6, SRR2 = 1e6, SRR3 = 2e6)
  v <- RiboCrypt:::collection_other_gene_cpm(other, sizes)
  expect_equal(v[["SRR1"]], v[["SRR2"]])                   # one peak vs flat: same gene total
  expect_equal(v[["SRR3"]], 10)
  expect_equal(names(v), colnames(other))
})
