# rc_load_region_cached() (speed 2026-12-02): same regions as ORFik::loadRegion(), read once per process.

test_that("rc_load_region_cached returns loadRegion()'s value (fallback without an optimized file)", {
  gtf <- system.file("extdata/references/danio_rerio", "annotations.gtf", package = "ORFik")
  skip_if(!nzchar(gtf))
  txdb <- suppressWarnings(suppressMessages(ORFik::loadTxdb(gtf)))
  expect_identical(rc_load_region_cached(txdb, "cds"), ORFik::loadRegion(txdb, "cds"))
  grl <- ORFik::loadRegion(txdb, "leaders")
  expect_identical(rc_load_region_cached(grl, "leaders", names(grl)[1]), ORFik::loadRegion(grl, "leaders", names(grl)[1]))
})

test_that("rc_load_region_cached on a collection: identical leaders, second read from memory", {
  df <- tryCatch(suppressMessages(ORFik::read.experiment("all_samples-Homo_sapiens", validate = FALSE)), error = function(e) NULL)
  skip_if(is.null(df), "human collection not on this machine")
  ids <- c("ENST00000337304", "ENST00000674920")  # ATF4 isoforms (showcase card)
  first <- rc_load_region_cached(df, "leaders", ids)
  expect_identical(first, ORFik::loadRegion(df, part = "leaders", names.keep = ids))
  testthat::local_mocked_bindings(loadRegion = function(...) stop("read again"), .package = "RiboCrypt")
  expect_identical(rc_load_region_cached(df, "leaders", ids), first)
  expect_identical(names(rc_load_region_cached(df, "leaders", ids[2])), ids[2])
})
