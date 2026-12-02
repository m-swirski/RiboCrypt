# Products of other workstreams registered under the contract without a rebuild (R/precompute_adopted.R)
test_that("gene_by_library and the codon atlas are registered with schemas", {
  reg <- rc_products()
  expect_true(all(c("gene_by_library", "gene_by_library_genes", "codon_atlas_libs", "codon_atlas_epa", "codon_atlas_w10_5",
                    "codon_atlas_consensus") %in% reg$id))
  expect_identical(rc_products("gene_by_library")$file, gene_by_library_file("%s"))
  expect_identical(rc_products("gene_by_library")$version, gene_by_library_version())
  expect_identical(rc_products("codon_atlas_libs")$version, 2L)
  expect_true(rc_products("codon_atlas_epa")$keyed)
  expect_false(rc_products("codon_atlas_consensus")$keyed)
  expect_false(any(reg[id %in% c("gene_by_library", "codon_atlas_libs")]$private))
})

test_that("adopt: manifest for an existing file after a schema check; inputs and version decide hit / stale", {
  dir <- withr::local_tempdir()
  src <- file.path(dir, "coef_all.fst"); writeLines("source v1", src)
  Sys.setFileTime(src, Sys.time() - 60)
  libs <- data.table::data.table(Run = c("SRR1", "SRR2"), study = "PRJ1", genes = c(3000L, 900L), cds_psites = c(5L, 6L),
                                 register = "ok", inhibitor = "chx", fraction = "", elongation = TRUE, quality = c("ok", "low_depth"))
  fst::write_fst(libs, file.path(dir, "codon_atlas_libs_homo_sapiens.fst"))
  expect_identical(rc_product_status_dir("codon_atlas_libs", dir, "homo_sapiens")$reason, "no manifest")
  # the reader helper keeps the owner's behaviour (file read) and says why it is not a contract hit
  plain <- rc_product_read_dir("codon_atlas_libs", dir, "homo_sapiens")
  expect_identical(rc_product_info(plain)$status, "stale")
  expect_identical(plain$Run, libs$Run); expect_identical(plain$quality, libs$quality)
  before <- file.mtime(file.path(dir, "codon_atlas_libs_homo_sapiens.fst"))
  m <- rc_product_adopt("codon_atlas_libs", dir, "homo_sapiens", inputs = src, runs = libs$Run, params = list(min_genes = 1000L))
  expect_true(file.exists(m))
  expect_identical(basename(m), ".codon_atlas_libs__homo_sapiens.manifest.rds")
  expect_identical(file.mtime(file.path(dir, "codon_atlas_libs_homo_sapiens.fst")), before)   # not rewritten
  man <- readRDS(m)
  expect_true(man$adopted); expect_identical(man$version, 2L); expect_identical(man$n_runs, 2L)
  expect_identical(rc_product_status_dir("codon_atlas_libs", dir, "homo_sapiens", runs = libs$Run)$status, "hit")
  expect_identical(rc_product_info(rc_product_read_dir("codon_atlas_libs", dir, "homo_sapiens"))$status, "hit")
  expect_identical(rc_product_status_dir("codon_atlas_libs", dir, "homo_sapiens", runs = "SRR1")$reason, "libraries changed")
  writeLines(c("source v2", "more"), src)
  expect_match(rc_product_status_dir("codon_atlas_libs", dir, "homo_sapiens")$reason, "input file")
  # a file that does not match the registered schema is not adopted, and not read
  fst::write_fst(data.frame(Run = "SRR1", offset = "x"), file.path(dir, "codon_atlas_epa_homo_sapiens.fst"))
  expect_error(rc_product_adopt("codon_atlas_epa", dir, "homo_sapiens"), "does not match its schema")
  expect_error(rc_product_read_dir("codon_atlas_epa", dir, "homo_sapiens"), "does not match its schema")
  # an input newer than the product: adopting would call a stale table fresh
  Sys.setFileTime(src, Sys.time() + 30)
  expect_error(rc_product_adopt("codon_atlas_libs", dir, "homo_sapiens", inputs = src), "Input newer than the product")
  expect_error(rc_product_adopt("codon_atlas_libs", dir, "mus_musculus"), "No file to adopt")
  expect_error(rc_product_adopt("codon_atlas_libs", "/x/Bio_data/y", "homo_sapiens"), "Bio_data")
  expect_identical(rc_product_status_dir("codon_atlas_libs", file.path(dir, "nope"), "homo_sapiens")$status, "miss")
  chk <- rc_adopted_products_check(codon_atlas = dir)
  expect_setequal(chk$id, c("codon_atlas_libs", "codon_atlas_epa", "codon_atlas_w10_5", "codon_atlas_consensus"))
  expect_identical(chk[id == "codon_atlas_w10_5", status], "miss")
})

test_that("gene_by_library manifests written by its builder are contract manifests", {
  dir <- withr::local_tempdir()
  runs <- c("SRR1", "SRR2", "SRR3")
  inp <- file.path(dir, "countTable_cds.qs"); writeLines("x", inp)
  for (part in gene_by_library_regions()) {
    f <- file.path(dir, gene_by_library_file(part))
    fst::write_fst(data.frame(Run = runs, ENSG1 = c(1, 2, 3)), f)
    saveRDS(list(id = "gene_by_library", key = part, version = gene_by_library_version(), runs_digest = gene_by_library_runs_digest(runs),
                 inputs = gene_by_library_input_sig(inp), built_at = "2026-12-01 23:49:25 UTC"), gene_by_library_manifest_path(dir, part))
  }
  fst::write_fst(data.frame(gene_id = "ENSG1", symbol = "A", tx_name = "ENST1", cds_len = 300L, utr5_len = 50L, utr3_len = 80L,
                            tx_len = 430L, primary = TRUE, cds_total = 6), file.path(dir, gene_by_library_file("genes")))
  saveRDS(list(id = "gene_by_library_genes", version = gene_by_library_version(), runs_digest = gene_by_library_runs_digest(runs),
               inputs = gene_by_library_input_sig(inp), built_at = "2026-12-01 23:49:25 UTC"), gene_by_library_manifest_path(dir, "genes"))
  # the same file names as the contract's
  expect_identical(gene_by_library_manifest_path(dir, "cds"), rc_product_manifest_path(file.path(dir, "gene_by_library_cds.fst"), "gene_by_library", "cds"))
  expect_identical(gene_by_library_manifest_path(dir, "genes"), rc_product_manifest_path(file.path(dir, "gene_by_library_genes.fst"), "gene_by_library_genes"))
  expect_identical(gene_by_library_runs_digest(runs), rc_product_runs_digest(runs))
  expect_identical(rc_product_status_dir("gene_by_library", dir, "cds", runs = runs)$status, "hit")
  expect_identical(rc_product_status_dir("gene_by_library_genes", dir)$status, "hit")
  chk <- rc_adopted_products_check(gene_by_library = dir)
  expect_identical(nrow(chk), 4L); expect_true(all(chk$status == "hit"))
  # the reader's own status is the contract's
  expect_identical(gene_by_library_status(dir, runs, check_inputs = TRUE)$status, "hit")
  # through a collection directory + staging root, as any contract product
  root <- withr::local_tempdir(); stage <- file.path(root, "all_samples-Test", "app_products"); dir.create(stage, recursive = TRUE)
  file.copy(list.files(dir, all.files = TRUE, full.names = TRUE, no.. = TRUE), stage)
  withr::local_options(list(RiboCrypt.product_root = root))
  got <- rc_product_get("gene_by_library", "/nowhere/all_samples-Test", "cds", runs = runs)
  expect_identical(rc_product_info(got)$source, "precomputed")
  expect_identical(got$Run, runs)
})
