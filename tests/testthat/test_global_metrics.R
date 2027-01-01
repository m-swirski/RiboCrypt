test_that("global_pause_score is log2 window mean over flank mean", {
  pos <- -10:9
  M <- matrix(1, nrow = 20, ncol = 2, dimnames = list(NULL, c("SRR1", "SRR2")))
  M[pos >= 0 & pos <= 1, "SRR2"] <- 7
  s <- global_pause_score(M, pos, win = c(0, 1), flank = c(5, 9), pseudo = 0.5)
  expect_equal(unname(s), c(0, log2(7.5 / 1.5)))
  expect_named(s, c("SRR1", "SRR2"))
  expect_error(global_pause_score(M, 1:3, c(0, 1), c(5, 9)))
})

test_that("global_motif_metrics and global_region_metrics read collection products", {
  dir <- withr::local_tempdir()
  dir.create(file.path(dir, "meta_collection_tables")); dir.create(file.path(dir, "QC_STATS"))
  pos <- -300:299
  pp <- data.frame(SRR1 = ifelse(pos >= 0 & pos <= 5, 10L, 2L), SRR2 = rep(2L, 600))
  tts <- data.frame(SRR1 = rep(3L, 600), SRR2 = ifelse(pos >= -8 & pos <= -2, 12L, 3L))
  fst::write_fst(pp, file.path(dir, "meta_collection_tables", "meta_collection_table_PP.fst"))
  fst::write_fst(tts, file.path(dir, "meta_collection_tables", "meta_collection_table_TTS.fst"))
  m <- global_motif_metrics(dir)
  expect_equal(m$Run, c("SRR1", "SRR2"))
  expect_equal(m$pause_PP, c(log2(10.5 / 2.5), 0))
  expect_equal(m$pause_TTS, c(0, log2(12.5 / 3.5)))
  expect_null(global_region_metrics(dir, c("SRR1", "SRR2")))
  expect_null(global_motif_metrics(withr::local_tempdir()))
})

test_that("region totals are matched by Run id, never by position", {
  dir <- withr::local_tempdir()
  dir.create(file.path(dir, "QC_STATS"))
  runs <- c("SRR1", "SRR2", "SRR3")
  save_totals <- function(ids) {
    values <- list(cds = c(99, 199, 399), leaders = c(49, 99, 399), trailers = c(9, 19, 39))
    for (r in names(values)) saveRDS(stats::setNames(values[[r]], ids), file.path(dir, "QC_STATS", paste0("totalCounts_", r, ".rds")))
  }
  save_totals(runs)
  expect_silent(reg <- global_region_metrics(dir, runs))
  expect_equal(reg$Run, runs)
  expect_equal(reg$cds_reads, c(99, 199, 399))
  expect_equal(reg$log2_leader_cds, log2(c(50 / 100, 100 / 200, 1)))
  expect_equal(reg$log2_trailer_cds, log2(c(10 / 100, 20 / 200, 40 / 400)))

  # reordered ids, in the request or in one file only
  expect_equal(global_region_metrics(dir, rev(runs)), reg[3:1])
  leaders <- file.path(dir, "QC_STATS", "totalCounts_leaders.rds")
  saveRDS(rev(readRDS(leaders)), leaders)
  expect_equal(global_region_metrics(dir, runs), reg)
  expect_equal(global_region_metrics(dir, "SRR2"), reg[2])   # a selection of the collection

  # same length, one id differs: that Run is named and NA, the others keep their own values
  save_totals(c("SRR9", "SRR1", "SRR2"))
  w <- testthat::capture_warnings(part <- global_region_metrics(dir, runs))
  expect_length(w, 3L)
  expect_match(w, "no total for 1 of 3 Runs.*SRR3")
  expect_equal(part$cds_reads, c(199, 399, NA))
  expect_true(is.na(part$log2_leader_cds[3]))

  # same length but library labels, no names, or duplicated ids: no region metrics
  save_totals(c("RFP_r1", "RFP_r2", "RFP_r3"))
  expect_warning(expect_null(global_region_metrics(dir, runs)), "none of the Runs")
  save_totals(NULL)
  expect_warning(expect_null(global_region_metrics(dir, runs)), "no Run ids")
  save_totals(c("SRR1", "SRR2", "SRR2"))
  expect_warning(expect_null(global_region_metrics(dir, runs)), "duplicated ids: SRR2")
  save_totals(runs)
  expect_warning(expect_null(global_region_metrics(dir, c("SRR1", "SRR1", "SRR2"))), "duplicated ids: SRR1")
})

test_that("the collection count matrix takes its column names from the Run ids of the table", {
  dir <- withr::local_tempdir()
  count_table <- function(runs) SummarizedExperiment::SummarizedExperiment(
    list(counts = matrix(1:4, 2, dimnames = list(c("t1", "t2"), c("RFP_r1", "RFP_r1")))),
    colData = S4Vectors::DataFrame(Run = runs))
  se <- NULL
  testthat::local_mocked_bindings(resFolder = function(x) dir, countTable = function(...) se, .package = "ORFik")
  rc_mem_clear("global_counts")
  withr::defer(rc_mem_clear("global_counts"))
  se <- count_table(c("SRR2", "SRR2"))
  expect_error(global_collection_counts("df"), "missing or duplicated Runs")
  se <- count_table(c("SRR2", NA))
  expect_error(global_collection_counts("df"), "missing or duplicated Runs")
  se <- count_table(c("SRR2", "SRR1"))
  expect_equal(global_collection_counts("df")["t1", ], c(SRR2 = 1L, SRR1 = 3L))
})

test_that("QC metrics are renamed, numeric and restricted to the runs", {
  qc <- data.frame(Run = c("SRR1", "SRR2", "SRR3"), Frame_usage_0 = c("0.8", "0.5", "x"),
                   pp_peak_strength = 1:3, other = 1)
  m <- suppressWarnings(global_qc_metrics(qc, c("SRR1", "SRR3")))
  expect_equal(names(m), c("Run", "frame0", "pp_peak"))
  expect_equal(m$frame0, c(0.8, NA))
  expect_null(global_qc_metrics(data.frame(Run = "SRR1", a = 1), "SRR1"))
  expect_identical(global_qc_table(qc), qc)
  expect_null(global_qc_table(data.frame(Run = "SRR1"), option = NULL))
})

test_that("gene-set scores use the paper sets and centre within study", {
  g <- c("RPL3", "RPS6", "EEF2", "ATF4", "DDIT3", "ACTB", "RPL3L")
  counts <- matrix(c(10, 10, 10, 1, 1, 100, 5,
                     20, 20, 20, 1, 1, 100, 5,
                     10, 10, 10, 50, 50, 100, 5), nrow = length(g), dimnames = list(g, c("A", "B", "C")))
  sets <- global_gene_sets()
  expect_equal(sets$TOP(g), c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(sets$ISR(g), c(FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE))
  s <- global_geneset_scores(counts)
  expect_true(s$score_ISR[3] > s$score_ISR[1])
  sc <- global_geneset_scores(counts, study = c("s1", "s1", "s2"))
  expect_equal(sc$score_TOP[3], 0)
  expect_equal(sc$score_TOP[1], -sc$score_TOP[2])
})

test_that("transcript counts collapse to the strongest transcript per gene", {
  counts <- matrix(c(1, 9, 5, 2, 8, 4), ncol = 2, dimnames = list(c("t1", "t2", "t3"), c("A", "B")))
  sym <- data.frame(ensembl_tx_name = c("t1", "t2", "t3"), external_gene_name = c("g", "g", ""))
  out <- global_counts_by_gene(counts, sym)
  expect_equal(rownames(out), "G")
  expect_equal(unname(out[1, ]), c(9, 8))
})

test_that("metrics merge, groups, values and colours follow the subset", {
  runs <- paste0("SRR", 1:5)
  merged <- global_merge_metrics(runs, list(data.table::data.table(Run = c("SRR2", "SRR1"), a = c(2, 1)),
                                            NULL, data.table::data.table(Run = "SRR5", b = 5)))
  expect_equal(merged$Run, runs)
  expect_equal(merged$a, c(1, 2, NA, NA, NA))
  expect_equal(global_metric_names(merged), c("a", "b"))
  expect_equal(levels(global_groups(NULL, runs)$group), "All")
  s <- rc_subset(list(stress = c("SRR3", "SRR9"), ctrl = c("SRR1", "SRR2")), "Homo sapiens")
  g <- global_groups(s, runs)
  expect_setequal(g$Run, c("SRR1", "SRR2", "SRR3"))
  expect_equal(levels(g$group), c("stress", "ctrl"))   # the selection's display order (names(s$groups) is sorted)
  meta <- data.frame(Run = runs, BioProject = c("P1", "P1", "P2", NA, "P3"), INHIBITOR = c("chx", "chx", "ltm", NA, "chx"))
  v <- global_values(merged, g, meta)
  expect_equal(names(v)[1:3], c("Run", "group", "study"))
  expect_equal(v$study[v$Run == "SRR3"], "P2")
  col <- global_colour_factor(v, meta, "INHIBITOR")
  expect_equal(as.character(col), c("chx", "chx", "ltm")[match(v$Run, c("SRR1", "SRR2", "SRR3"))])
  many <- data.frame(Run = paste0("R", 1:30), X = paste0("l", 1:30))
  expect_equal(nlevels(global_colour_factor(data.frame(Run = many$Run), many, "X", max_levels = 5)), 5L)
  pal <- global_palette(c("a", "Other"))
  expect_equal(unname(pal["Other"]), "#BBBBBB")
  expect_equal(unname(global_metric_labels(c("pause_PP", "zzz"))), c("pause_PP", "zzz"))
  expect_equal(names(global_metric_labels("pause_PP")), "Pro-Pro pause (log2 vs flank)")
})

test_that("library metrics path option accepts a file, a directory or a named vector", {
  dir <- withr::local_tempdir()
  f <- file.path(dir, "library_metrics_all_samples-Homo_sapiens.fst")
  fst::write_fst(data.frame(Run = "SRR1", x = 1), f)
  expect_null(global_metrics_path("all_samples-Homo_sapiens", option = NULL))
  expect_equal(global_metrics_path("all_samples-Homo_sapiens", option = dir), f)
  expect_equal(global_metrics_path("all_samples-Homo_sapiens", option = f), f)
  expect_equal(global_metrics_path("all_samples-Homo_sapiens", option = c(`all_samples-Homo_sapiens` = f)), f)
  expect_null(global_metrics_path("all_samples-Mus_musculus", option = c(`all_samples-Homo_sapiens` = f)))
  expect_null(global_metrics_path("all_samples-Mus_musculus", option = dir))
})

test_that("scatter uses one WebGL trace on desktop and SVG on phones", {
  v <- data.table::data.table(Run = paste0("SRR", 1:4), study = "P1", a = c(1, 2, 3, NA), b = 4:1)
  col <- factor(c("x", "x", "y", "y"))
  desk <- plotly::plotly_build(global_scatter_plot(v, "a", "b", col, is_cellphone = FALSE))$x$data
  phone <- plotly::plotly_build(global_scatter_plot(v, "a", "b", col, is_cellphone = TRUE))$x$data
  expect_equal(desk[[1]]$type, "scattergl")
  expect_equal(phone[[1]]$type, "scatter")
  expect_equal(as.character(desk[[1]]$customdata), c("SRR1", "SRR2", "SRR3"))
  expect_equal(sum(vapply(desk, function(t) isTRUE(t$showlegend), logical(1))), 2L)
  expect_true(all(vapply(desk[-1], function(t) t$type == "scatter", logical(1))))
  expect_true(global_scatter_plot(v, "a", "b", col)$x$layout$showlegend)
})
