test_that("isoform pick follows the library-size rule: primary table, longest CDS, longest transcript, name", {
  tl <- data.frame(tx_name = c("a", "b", "c", "d", "e"), gene_id = c("g1", "g1", "g2", "g2", "g3"),
                   tx_len = c(10L, 99L, 50L, 60L, 5L), cds_len = c(9L, 90L, 30L, 30L, 3L), utr5_len = 1L, utr3_len = 1L)
  pick <- gene_by_library_pick_isoforms(tl$tx_name, tl, primary = "a")
  expect_equal(pick$tx_name, c("a", "d", "e"))
  expect_equal(pick$primary, c(TRUE, FALSE, FALSE))
  expect_equal(gene_by_library_pick_isoforms(c("b", "c"), tl, primary = "a")$tx_name, c("b", "c"))  # primary not in the table
})

test_that("builder keys rows by Run from colData, never by column name or position", {
  fx <- gbl_fixture()
  res <- gene_by_library_build(fx$collection, fx$reference, fx$out, read_table = fx$read_table)
  expect_equal(res$runs, fx$runs)
  expect_equal(res$genes$gene_id, c("G1", "G2", "G3"))
  expect_equal(res$genes$tx_name, c("T1a", "T2", "T3"))
  expect_equal(res$genes$symbol, c("ALPHA", "BETA", "G3"))
  cds <- fst::read_fst(file.path(fx$out, "gene_by_library_cds.fst"))
  expect_equal(cds$Run, fx$runs)
  expect_true(all(grepl("^[SED]RR", cds$Run)))
  expect_type(cds$G1, "integer")
  expect_equal(cds$G1, unname(fx$counts$cds["T1a", ]))
  leaders <- fst::read_fst(file.path(fx$out, "gene_by_library_leaders.fst"))
  expect_equal(leaders$G2, rep(0L, 12))  # transcript without a leader row
  expect_equal(unname(res$validation$regions_over_libsize[["50%"]]), 1)
  man <- readRDS(gene_by_library_manifest_path(fx$out, "cds"))
  expect_equal(man$version, gene_by_library_version())
  expect_equal(man$runs_digest, gene_by_library_runs_digest(rev(fx$runs)))
  expect_true(all(c("path", "size", "mtime") %in% names(man$inputs)))
  expect_equal(man$key, "cds")
  expect_true(file.exists(gene_by_library_manifest_path(fx$out, "genes")))
})

test_that("builder refuses tables without Run, with other Runs than the library sizes, and local collections", {
  fx <- gbl_fixture()
  no_run <- function(file) { se <- fx$read_table(file); SummarizedExperiment::colData(se)$Run <- NULL; se }
  expect_error(gene_by_library_build(fx$collection, fx$reference, fx$out, read_table = no_run), "no Run")
  other <- function(file) { se <- fx$read_table(file); SummarizedExperiment::colData(se)$Run[1] <- "SRR999"; se }
  expect_error(gene_by_library_build(fx$collection, fx$reference, fx$out, read_table = other), "Runs differ")
  dup <- function(file) { se <- fx$read_table(file); SummarizedExperiment::colData(se)$Run[2] <- fx$runs[1]; se }
  expect_error(gene_by_library_build(fx$collection, fx$reference, fx$out, read_table = dup), "duplicated")
  # a library size vector that does not belong to these counts fails the validation
  saveRDS(stats::setNames(fx$sizes * 3, fx$runs), file.path(fx$collection, "QC_STATS", "libSizes_gene_mrna.rds"))
  expect_error(gene_by_library_build(fx$collection, fx$reference, fx$out, read_table = fx$read_table), "Validation failed")
  local <- file.path(fx$root, "local_private"); dir.create(local)
  expect_error(gene_by_library_build(local, fx$reference, fx$out, read_table = fx$read_table), "public collections only")
})

test_that("reader joins by Run and CPM = count / libSize[Run] * 1e6", {
  fx <- gbl_fixture()
  gene_by_library_build(fx$collection, fx$reference, fx$out, read_table = fx$read_table)
  shuffled <- fx$sizes[sample(length(fx$sizes))]  # sizes in another order: the join must not care
  x <- gene_by_library_read(fx$collection, "G1", lib_sizes = shuffled, option = fx$out)
  expect_equal(names(x), c("Run", "cds", "leaders", "trailers", "lib_size", "cpm"))
  expect_equal(nrow(x), 12L)
  i <- 5L
  expect_equal(x$cpm[i], unname(fx$counts$cds["T1a", i]) / fx$sizes[[fx$runs[i]]] * 1e6)
  expect_equal(x$lib_size, unname(fx$sizes[x$Run]))
  expect_equal(attr(x, "rc_product")$source, "precomputed")
  expect_equal(attr(x, "gene")$tx_name, "T1a")
  expect_equal(nrow(attr(x, "gene")), 1L)
  # app gene values and symbols resolve; unknown genes give NULL
  expect_equal(gene_by_library_read(fx$collection, "ALPHA-G1", lib_sizes = fx$sizes, option = fx$out)$cds, x$cds)
  expect_equal(gene_by_library_read(fx$collection, "beta", lib_sizes = fx$sizes, option = fx$out)$cds, unname(fx$counts$cds["T2", ]))
  expect_null(gene_by_library_read(fx$collection, "NOPE", lib_sizes = fx$sizes, option = fx$out))
  # the collection's own app_products wins over the option; named option vectors select by collection
  named <- stats::setNames(fx$out, basename(fx$collection))
  expect_equal(gene_by_library_dir(fx$collection, named), fx$out)
  expect_null(gene_by_library_dir(fx$collection, c(other = fx$out)))
})

test_that("product status: miss, stale (version, libraries, inputs), schema; fallback is used then", {
  fx <- gbl_fixture()
  expect_equal(gene_by_library_status(NULL)$status, "miss")
  gene_by_library_build(fx$collection, fx$reference, fx$out, read_table = fx$read_table)
  rm(list = ls(gene_by_library_cache), envir = gene_by_library_cache)
  expect_equal(gene_by_library_status(fx$out, fx$runs)$status, "hit")
  expect_equal(gene_by_library_status(fx$out, c(fx$runs, "SRR9"))$status, "stale")
  man_path <- gene_by_library_manifest_path(fx$out, "genes")
  man <- readRDS(man_path)
  saveRDS(utils::modifyList(man, list(version = 99L)), man_path)
  rm(list = ls(gene_by_library_cache), envir = gene_by_library_cache)
  st <- gene_by_library_status(fx$out, fx$runs)
  expect_equal(st$status, "stale"); expect_match(st$reason, "version")
  saveRDS(man, man_path)
  saveRDS(fx$sizes, file.path(fx$collection, "QC_STATS", "libSizes_gene_mrna.rds"))  # same content, new mtime/size check
  Sys.setFileTime(file.path(fx$collection, "QC_STATS", "libSizes_gene_mrna.rds"), Sys.time() + 100)
  rm(list = ls(gene_by_library_cache), envir = gene_by_library_cache)
  expect_match(gene_by_library_status(fx$out, fx$runs)$reason, "input file")
  expect_equal(gene_by_library_status(fx$out, fx$runs, check_inputs = FALSE)$status, "hit")
  unlink(gene_by_library_manifest_path(fx$out, "cds"))
  rm(list = ls(gene_by_library_cache), envir = gene_by_library_cache)
  expect_equal(gene_by_library_status(fx$out, fx$runs, check_inputs = FALSE)$reason, "no manifest")
  # no product and no experiment: NULL; with an experiment the live path computes CDS counts by Run
  expect_null(gene_by_library_read(fx$collection, "G1", lib_sizes = fx$sizes, option = NULL))
  live_counts <- fx$counts$cds; colnames(live_counts) <- fx$runs
  testthat::local_mocked_bindings(
    global_collection_counts = function(df, region = "cds") live_counts,
    gene_by_library_genes_live = function(df) gene_by_library_gene_table(
      gene_by_library_pick_isoforms(rownames(live_counts), fst::read_fst(file.path(fx$reference, "ORFik_optimized", "ann_x_txLengths.fst")), "T1a")))
  x <- gene_by_library_read(fx$collection, "G1", df = "experiment", lib_sizes = fx$sizes, option = NULL)
  expect_equal(attr(x, "rc_product")$source, "live")
  expect_equal(x$cds, unname(fx$counts$cds["T1a", ]))
  expect_true(all(is.na(x$leaders)))
  expect_equal(x$cpm, x$cds / unname(fx$sizes[x$Run]) * 1e6)
})

test_that("study medians: one row per (group, study); boxes need 3 studies; tau limits", {
  dt <- data.table::data.table(Run = paste0("R", 1:8), cpm = c(1, 3, 10, 20, 30, 5, 100, 7))
  meta <- data.table::data.table(Run = c(paste0("R", 1:7), "R9"), BioProject = c("A", "A", "B", "C", "D", "E", "E", "Z"),
                                 TISSUE = c(rep("liver", 5), "brain", "brain", "x"), CELL_LINE = c(rep("HepG2", 5), "", "", ""))
  s <- gene_group_summary(dt, meta)
  expect_equal(attr(s, "dropped"), 1L)  # R8 has no metadata
  expect_equal(nrow(s), 5L)
  expect_false(anyDuplicated(s[, .(group, study)]) > 0)
  expect_equal(s[group == "liver | HepG2" & study == "A"]$value, 2)
  expect_equal(s[group == "liver | HepG2" & study == "A"]$n_libraries, 2L)
  st <- gene_group_stats(s)
  expect_equal(st[group == "liver | HepG2"]$n_studies, 4L)
  expect_true(st[group == "liver | HepG2"]$box)
  expect_equal(st[group == "liver | HepG2"]$median, 15)
  expect_false(st[group == "brain"]$box)             # 1 study: no box
  expect_true(is.na(st[group == "brain"]$q25))
  two <- gene_group_stats(data.table::data.table(group = "g", study = c("a", "b"), n_libraries = 1L, value = c(1, 2)))
  expect_false(two$box)
  expect_equal(gene_group_label(data.frame(TISSUE = c("liver", "", NA, "blood"), CELL_LINE = c("Huh7", "HeLa", "", NA))),
               c("liver | Huh7", "HeLa", "unknown", "blood"))
  expect_equal(gene_tau(c(0, 0, 5, 0)), 1)
  expect_equal(gene_tau(c(2, 2, 2)), 0)
  expect_true(is.na(gene_tau(c(0, 0))))
  expect_true(is.na(gene_tau(3)))
  expect_equal(gene_region_ratio(c(10, 10), c(100, 5), 50, 500, min_cds = 30)[1], log2((10.5 / 50) / (100.5 / 500)))
  expect_true(is.na(gene_region_ratio(c(10, 10), c(100, 5), 50, 500, min_cds = 30)[2]))
  expect_true(all(is.na(gene_region_ratio(1, 100, 0, 500))))
})

test_that("staged human product matches the collection count table and library sizes (server data)", {
  stage <- path.expand("~/shared_workspace/open_workspace/claude-megafst/ribocrypt_app_20261201/phase3/buildF1/products/all_samples-Homo_sapiens/app_products")
  coll <- path.expand("~/livemount/Bio_data/processed_data/all_samples-Homo_sapiens")
  skip_if_not(file.exists(file.path(stage, "gene_by_library_cds.fst")) && dir.exists(coll), "staged human product not on this machine")
  sizes <- collection_lib_sizes(file.path(coll, "QC_STATS", "libSizes_gene_mrna.rds"))
  x <- gene_by_library_read(coll, "ALB", lib_sizes = sizes, option = stage)
  expect_equal(nrow(x), length(sizes))
  expect_true(all(grepl("^[SED]RR[0-9]+$", x$Run)))
  expect_setequal(x$Run, names(sizes))
  expect_equal(x$cpm, x$cds / unname(sizes[x$Run]) * 1e6)
  expect_equal(attr(x, "gene")$symbol, "ALB")
  expect_lt(attr(x, "rc_product")$seconds, 2)
})
