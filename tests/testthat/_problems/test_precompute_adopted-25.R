# Extracted from test_precompute_adopted.R:25

# test -------------------------------------------------------------------------
dir <- withr::local_tempdir()
src <- file.path(dir, "coef_all.fst")
writeLines("source v1", src)
Sys.setFileTime(src, Sys.time() - 60)
libs <- data.table::data.table(Run = c("SRR1", "SRR2"), study = "PRJ1", genes = c(3000L, 900L), cds_psites = c(5L, 6L),
                                 register = "ok", inhibitor = "chx", fraction = "", elongation = TRUE, quality = c("ok", "low_depth"))
fst::write_fst(libs, file.path(dir, "codon_atlas_libs_homo_sapiens.fst"))
expect_identical(rc_product_status_dir("codon_atlas_libs", dir, "homo_sapiens")$reason, "no manifest")
plain <- rc_product_read_dir("codon_atlas_libs", dir, "homo_sapiens")
expect_identical(rc_product_info(plain)$status, "stale")
expect_equal(as.data.frame(plain), as.data.frame(libs), ignore_attr = TRUE)
