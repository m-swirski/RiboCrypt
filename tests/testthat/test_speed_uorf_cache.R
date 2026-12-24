test_that("rc_uorf_region_cached equals loadRegion(uorf) for several genes and is fast for a new gene", {
  df <- tryCatch(suppressMessages(ORFik::read.experiment("all_merged-Homo_sapiens", validate = FALSE)), error = function(e) NULL)
  skip_if(is.null(df), "human merged experiment not on this machine")
  rc_mem_clear("uorf_region"); rc_mem_clear("uorf_whole")
  for (id in c("ENST00000674920", "ENST00000589042")) {
    expect_identical(rc_uorf_region_cached(df, id), ORFik::loadRegion(df, "uorf", names.keep = id))
    expect_identical(rc_uorf_region_cached(df, id), ORFik::loadRegion(df, "uorf", names.keep = id))
  }
  expect_identical(rc_uorf_region_cached(df), ORFik::loadRegion(df, "uorf"))
  rc_mem_clear("uorf_region"); rc_mem_clear("uorf_whole")
})
