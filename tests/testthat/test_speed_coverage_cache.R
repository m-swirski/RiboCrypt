# rc_coverage_cached(), rc_translon_file_cached(), rc_uorf_region_cached() (rc_loadtime a6, 2026-12-24)

test_that("rc_file_signature changes with content and mtime, and tolerates missing files", {
  f <- tempfile(); writeLines("a", f)
  s1 <- rc_file_signature(f)
  writeLines("abc", f); Sys.setFileTime(f, Sys.time() + 5)
  expect_false(identical(s1, rc_file_signature(f)))
  expect_type(rc_file_signature(file.path(tempdir(), "no_such_file")), "character")
})

test_that("rc_coverage_cached computes once per file + region + withFrames, returns independent copies", {
  rc_mem_clear("coverage_region")
  f <- tempfile(fileext = ".bigWig"); writeLines("x", f)
  grl <- GenomicRanges::GRangesList(a = GenomicRanges::GRanges("1", IRanges::IRanges(1, 9), "+"))
  n <- 0L
  comp <- function() { n <<- n + 1L; data.table::data.table(genes = "a", count = 1:3) }
  r1 <- rc_coverage_cached(grl, f, TRUE, comp)
  r1[, count := 0L]  # callers modify by reference: must not reach the cache
  r2 <- rc_coverage_cached(grl, f, TRUE, comp)
  expect_equal(n, 1L)
  expect_identical(r2$count, 1:3)
  rc_coverage_cached(grl, f, FALSE, comp); expect_equal(n, 2L)               # other withFrames
  grl2 <- GenomicRanges::GRangesList(a = GenomicRanges::GRanges("1", IRanges::IRanges(2, 9), "+"))
  rc_coverage_cached(grl2, f, TRUE, comp); expect_equal(n, 3L)               # other region
  writeLines("changed", f); Sys.setFileTime(f, Sys.time() + 5)
  rc_coverage_cached(grl, f, TRUE, comp); expect_equal(n, 4L)                # file changed: new key
  # not a file path: never cached
  rc_coverage_cached(grl, "no_such.bigWig", TRUE, comp); rc_coverage_cached(grl, "no_such.bigWig", TRUE, comp)
  expect_equal(n, 6L)
  rc_mem_clear("coverage_region")
})

test_that("rc_coverage_cached is off with a zero memory budget", {
  old <- options(RiboCrypt.memory_cache_mb = 0); on.exit(options(old))
  f <- tempfile(); writeLines("x", f); n <- 0L
  grl <- GenomicRanges::GRangesList(a = GenomicRanges::GRanges("1", IRanges::IRanges(1, 9), "+"))
  comp <- function() { n <<- n + 1L; data.table::data.table(count = 1L) }
  rc_coverage_cached(grl, f, TRUE, comp); rc_coverage_cached(grl, f, TRUE, comp)
  expect_equal(n, 2L)
})

test_that("getRiboProfile with bigwig paths: cached result identical to the uncached one", {
  df <- tryCatch(suppressMessages(ORFik::read.experiment("all_merged-Homo_sapiens", validate = FALSE)), error = function(e) NULL)
  skip_if(is.null(df), "human merged experiment not on this machine")
  reads <- get_track_paths(df)[[1]]
  skip_if(!all(file.exists(reads)))
  grl <- ORFik::loadRegion(df, "mrna", names.keep = "ENST00000674920")  # ATF4
  rc_mem_clear("coverage_region")
  old <- options(RiboCrypt.memory_cache_mb = 0)
  ref <- getRiboProfile(grl, reads, 1)
  options(old)
  first <- getRiboProfile(grl, reads, 1)
  second <- getRiboProfile(grl, reads, 1)
  expect_true(any(startsWith(names(.rc_mem$size), "coverage_region")))
  expect_identical(first, ref)
  expect_identical(second, ref)
  options(RiboCrypt.memory_cache_mb = 0); ref9 <- getRiboProfile(grl, reads, 9); options(old)
  expect_identical(getRiboProfile(grl, reads, 9), ref9)
  expect_identical(getRiboProfile(grl, reads, 9), ref9)
  rc_mem_clear("coverage_region")
})

test_that("rc_translon_file_cached reads a file once and rereads when it changes", {
  f <- tempfile(fileext = ".rds"); saveRDS(list(a = 1), f)
  rc_mem_clear("translon_file")
  expect_identical(rc_translon_file_cached(f), list(a = 1))
  unlink(f)  # a cached entry survives file deletion only for the same signature (missing file = other key)
  saveRDS(list(a = 2, b = 3), f); Sys.setFileTime(f, Sys.time() + 5)
  expect_identical(rc_translon_file_cached(f), list(a = 2, b = 3))
  rc_mem_clear("translon_file")
})
