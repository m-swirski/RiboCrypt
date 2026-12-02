# Extracted from test_precompute_adopted.R:72

# test -------------------------------------------------------------------------
dir <- withr::local_tempdir()
runs <- c("SRR1", "SRR2", "SRR3")
inp <- file.path(dir, "countTable_cds.qs")
writeLines("x", inp)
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
expect_identical(gene_by_library_manifest_path(dir, "cds"), rc_product_manifest_path(file.path(dir, "gene_by_library_cds.fst"), "gene_by_library", "cds"))
expect_identical(gene_by_library_manifest_path(dir, "genes"), rc_product_manifest_path(file.path(dir, "gene_by_library_genes.fst"), "gene_by_library_genes"))
expect_identical(gene_by_library_runs_digest(runs), rc_product_runs_digest(runs))
expect_identical(rc_product_status_dir("gene_by_library", dir, "cds", runs = runs)$status, "hit")
expect_identical(rc_product_status_dir("gene_by_library_genes", dir)$status, "hit")
chk <- rc_adopted_products_check(gene_by_library = dir)
