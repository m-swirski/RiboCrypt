# Content fingerprints of shared table inputs (Håkon 2026-12-10): a rewrite of FINAL_LIST.csv /
# the QC csv with the same used rows stays fresh, a real label change goes stale.
local_content_product <- function(env = parent.frame()) {
  rc_product_register("test_content", "test_content.fst", version = 1L, schema = c(Run = "character", value = "numeric"))
  root <- withr::local_tempdir(.local_envir = env)
  coll <- file.path(root, "all_samples-Test")
  dir.create(file.path(coll, "app_products"), recursive = TRUE)
  withr::local_options(list(RiboCrypt.product_root = NULL, RiboCrypt.product_cache_dir = NULL), .local_envir = env)
  rc_product_content_reset()
  coll
}
sheet <- function(condition_srr1 = "WT", extra_rows = 0L, keep_srr2 = "TRUE", notes = "x") {
  x <- data.table::data.table(Run = c("SRR1", "SRR2", "SRR9"), BioProject = c("PRJ1", "PRJ1", "PRJ9"),
                              KEEP = c("TRUE", keep_srr2, "TRUE"), CONDITION = c(condition_srr1, "KO", "WT"), NOTES = notes)
  if (extra_rows) x <- rbind(x, data.table::data.table(Run = paste0("SRX", seq_len(extra_rows)), BioProject = "PRJ7",
                                                       KEEP = "TRUE", CONDITION = "WT", NOTES = "new"))
  x
}
rewrite <- function(x, path) {  # new mtime even within the same second
  data.table::fwrite(x, path)
  Sys.setFileTime(path, Sys.time() + stats::runif(1, 5, 50))
}
val <- data.table::data.table(Run = c("SRR1", "SRR2"), value = c(1, 2))

test_that("digest is the shared massiveNGSpipe algorithm (golden values)", {
  f <- withr::local_tempfile(fileext = ".csv")
  data.table::fwrite(data.table::data.table(Run = c("SRR2", "SRR1", "SRR3"), KEEP = c("TRUE", "TRUE", "FALSE"),
                                            CONDITION = c("KO", "WT", NA), EXTRA = 1:3), f)
  # Same values in massiveNGSpipe tests/testthat/test-collection_products.R
  expect_identical(rc_product_content_digest(f, "Run", c("SRR1", "SRR2"), c("KEEP", "CONDITION")), "3422117e98f8d70c")
  expect_identical(rc_product_content_digest(f, "Run", c("SRR3", "SRR1"), c("KEEP", "CONDITION", "MISSINGCOL")), "cedbb975ea87be21")
  expect_true(is.na(rc_product_content_digest(paste0(f, ".gone"), "Run", "SRR1", "KEEP")))
})

test_that("FINAL_LIST rewrite with identical used content stays fresh; a label change goes stale", {
  coll <- local_content_product()
  fl <- file.path(coll, "FINAL_LIST.csv"); data.table::fwrite(sheet(), fl)
  other <- file.path(coll, "counts.txt"); writeLines("1", other)
  spec <- list(rc_product_content_spec(fl, "Run", c("SRR1", "SRR2"), c("KEEP", "CONDITION")))
  rc_product_write("test_content", val, file.path(coll, "app_products"), inputs = c(fl, other), runs = val$Run, content = spec)
  man <- readRDS(file.path(coll, "app_products", ".test_content.manifest.rds"))
  expect_length(man$content, 1L)
  expect_identical(man$content[[1]]$digest, rc_product_content_digest(fl, "Run", c("SRR1", "SRR2"), c("KEEP", "CONDITION")))
  expect_identical(rc_product_status("test_content", coll)$status, "hit")

  rewrite(sheet(), fl)                                    # byte-identical rewrite, new mtime
  expect_identical(rc_product_status("test_content", coll)$status, "hit")
  rewrite(sheet(extra_rows = 50L, notes = "y")[c(4:53, 3:1)], fl)  # other studies' rows, unused column, row order
  expect_identical(rc_product_status("test_content", coll)$status, "hit")
  rewrite(sheet(condition_srr1 = "KO"), fl)               # real label change of a used row
  st <- rc_product_status("test_content", coll)
  expect_identical(st$status, "stale")
  expect_match(st$reason, "FINAL_LIST.csv")
  rewrite(sheet(), fl)                                    # changed back: fresh again
  expect_identical(rc_product_status("test_content", coll)$status, "hit")
  rewrite(sheet(keep_srr2 = "FALSE"), fl)                 # KEEP flip of a used row
  expect_identical(rc_product_status("test_content", coll)$status, "stale")
  rewrite(sheet(), fl)
  writeLines("2", other); Sys.setFileTime(other, Sys.time() + 100)  # an input without a fingerprint still uses size + mtime
  expect_identical(rc_product_status("test_content", coll)$status, "stale")
  writeLines("1", other)
  unlink(fl)                                              # missing file: stale
  expect_identical(rc_product_status("test_content", coll)$status, "stale")
})

test_that("fingerprints are cached per (path, size, mtime): one read per rewrite", {
  coll <- local_content_product()
  fl <- file.path(coll, "FINAL_LIST.csv"); data.table::fwrite(sheet(), fl)
  spec <- list(rc_product_content_spec(fl, "Run", c("SRR1", "SRR2"), c("KEEP", "CONDITION")))
  rc_product_write("test_content", val, file.path(coll, "app_products"), inputs = fl, content = spec)
  rewrite(sheet(), fl)
  reads <- 0L
  testthat::local_mocked_bindings(rc_product_content_table = function(path, cols) {
    reads <<- reads + 1L
    data.table::fread(path, select = cols, colClasses = "character")
  })
  for (i in 1:5) expect_identical(rc_product_status("test_content", coll)$status, "hit")
  expect_identical(reads, 1L)
  rewrite(sheet(), fl)
  for (i in 1:3) rc_product_status("test_content", coll)
  expect_identical(reads, 2L)
})

test_that("backfill records fingerprints only for inputs unchanged since the build", {
  coll <- local_content_product()
  out <- file.path(coll, "app_products")
  fl <- file.path(coll, "FINAL_LIST.csv"); data.table::fwrite(sheet(), fl)
  qc <- file.path(coll, "qc.csv"); data.table::fwrite(sheet(), qc)
  rc_product_write("test_content", val, out, inputs = c(fl, qc))
  rewrite(sheet(notes = "later"), qc)
  mpath <- file.path(out, ".test_content.manifest.rds")
  skipped <- rc_product_content_backfill(mpath, list(rc_product_content_spec(fl, "Run", val$Run, c("KEEP", "CONDITION")),
                                                     rc_product_content_spec(qc, "Run", val$Run, c("KEEP", "CONDITION"))))
  expect_identical(skipped, path.expand(qc))
  expect_length(readRDS(mpath)$content, 1L)
  rewrite(sheet(), fl)
  expect_identical(rc_product_status("test_content", coll)$status, "stale")   # qc has no fingerprint
  expect_error(rc_product_content_backfill(file.path("/x/Bio_data/p", ".m.rds"), list()), "Bio_data")
})

test_that("differential study content: Run rows of the metadata, BioProject + kept-target rows of the duplicate sheet", {
  root <- withr::local_tempdir()
  fl <- file.path(root, "FINAL_LIST.csv"); data.table::fwrite(sheet(), fl)
  nr <- file.path(root, "next_round_manual.csv")
  data.table::fwrite(data.table::data.table(Run = c("SRR5", "SRR6", "SRR8"), BioProject = c("PRJ1", "PRJ1", "PRJ3"),
                                            KEEP = c("FALSE", "TRUE", "TRUE"), LIBRARYTYPE = "RFP",
                                            COMMENT = c("duplicate of SRR8", "", "")), nr)
  sp <- differential_study_content(c("SRR1", "SRR2"), "PRJ1", fl, nr)
  expect_length(sp, 3L)
  expect_identical(vapply(sp, `[[`, "", "key_col"), c("Run", "BioProject", "Run"))
  expect_identical(sp[[3]]$keys, "SRR8")
  expect_true(all(c("KEEP", "CONDITION", "LIBRARYTYPE") %in% sp[[1]]$cols))
  expect_true("COMMENT" %in% sp[[2]]$cols)
})
