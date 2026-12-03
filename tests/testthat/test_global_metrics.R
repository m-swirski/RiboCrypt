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
  for (r in c("cds", "leaders", "trailers")) {
    saveRDS(c(lib_a = c(cds = 99, leaders = 49, trailers = 9)[[r]], lib_a = 1),
            file.path(dir, "QC_STATS", paste0("totalCounts_", r, ".rds")))
  }
  reg <- global_region_metrics(dir, c("SRR1", "SRR2")) # duplicated names: matched by position
  expect_equal(reg$log2_leader_cds, c(log2(50 / 100), 0))
  expect_equal(reg$log2_trailer_cds, c(log2(10 / 100), 0))
  expect_null(global_region_metrics(dir, "SRR1"))
  expect_null(global_motif_metrics(withr::local_tempdir()))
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
