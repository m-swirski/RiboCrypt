global_test_values <- function() {
  data.table::data.table(
    Run = paste0("SRR", 1:10),
    group = factor(rep(c("ctrl", "kd"), 5), levels = c("ctrl", "kd")),
    study = c(rep("P1", 4), rep("P2", 4), "P3", "P3"),
    pause = c(1, 2, 1.1, 2.1, 5, 6, 5.1, 6.1, 9, 9),
    flat = 1)
}

test_that("pair table keeps two groups and, within study, only studies holding both", {
  v <- global_test_values()
  v$group[9:10] <- "ctrl"
  expect_equal(nrow(global_pair_table(v, "ctrl", "kd")), 10L)
  w <- global_pair_table(v, "ctrl", "kd", within_study = TRUE)
  expect_equal(sort(unique(w$study)), c("P1", "P2"))
  expect_type(w$group, "character")
  expect_error(global_pair_table(v, "ctrl", "ctrl"), "two different")
})

test_that("metric difference is comparison minus reference, within study uses study medians", {
  v <- global_test_values()
  across <- global_metric_diff(v, c("pause", "flat"), "ctrl", "kd")
  p <- across[metric == "pause"]
  expect_equal(c(p$n_ref, p$n_cmp, p$n_studies), c(5L, 5L, 3L))
  expect_equal(p$difference, median(v[group == "kd", pause]) - median(v[group == "ctrl", pause]))
  within <- global_metric_diff(v, c("pause", "flat"), "ctrl", "kd", within_study = TRUE)
  p <- within[metric == "pause"]
  expect_equal(p$difference, 1)
  expect_true(p$p_value < across[metric == "pause", p_value])
  expect_equal(within[metric == "flat", difference], 0)
  expect_true(all(c("fdr", "median_ref", "median_cmp") %in% names(within)))
})

test_that("gene-level differences find the changed gene and follow the DEG_plot format", {
  set.seed(1)
  runs <- paste0("SRR", 1:8)
  counts <- matrix(stats::rpois(8 * 50, 200), nrow = 50, dimnames = list(paste0("G", 1:50), runs))
  counts["G1", 5:8] <- counts["G1", 5:8] * 8
  tab <- data.table::data.table(Run = runs, group = rep(c("ctrl", "kd"), each = 4), study = rep(c("P1", "P2"), 4))
  res <- global_gene_diff(counts, tab, "ctrl", "kd")
  expect_equal(res$id[1], "G1")
  expect_true(res$LFC[1] > 2)
  expect_equal(res$Regulation[1], "Significant")
  expect_true(all(c("id", "LFC", "meanCounts", "Regulation", "contrast", "padj") %in% names(res)))
  expect_equal(res$contrast[1], "Comparison: kd vs ctrl")
  w <- global_gene_diff(counts, tab, "ctrl", "kd", within_study = TRUE)
  expect_equal(w$id[1], "G1")
  expect_error(global_gene_diff(counts[, 1:5], tab, "ctrl", "kd"), "at least two")
  p <- DEG_plot(data.table::copy(res), add_search_bar = FALSE)
  expect_s3_class(p, "plotly")
  expect_equal(global_svg_traces(p)$x$data[[1]]$type, "scatter")
})

test_that("codon dwell differences per site, within study", {
  coef <- data.table::CJ(Run = paste0("SRR", 1:4), offset = -2:0, codon = c("TGG", "CCA"))
  coef[, `:=`(window = "EPA", beta = 0, se = 0.1)]
  coef[Run %in% c("SRR2", "SRR4") & offset == 0 & codon == "TGG", beta := 0.4]
  tab <- data.table::data.table(Run = paste0("SRR", 1:4), group = c("ctrl", "trp", "ctrl", "trp"), study = c("P1", "P1", "P2", "P2"))
  res <- global_dwell_diff(coef, tab, "ctrl", "trp")
  expect_equal(nrow(res), 6L)
  expect_equal(levels(res$site), c("E", "P", "A"))
  a <- res[site == "A" & codon == "TGG"]
  expect_equal(a$difference, 0.4)
  expect_equal(a$aa, "W")
  expect_equal(a$n_studies, 2L)
  expect_equal(a$z, 0.4 / (sqrt(0.1^2 + 0.1^2) * sqrt(2) / 2))
  expect_equal(res[site == "P" & codon == "TGG", difference], 0)
  expect_error(global_dwell_diff(coef[Run == "SRR9"], tab, "ctrl", "trp"), "No dwell")
  expect_s3_class(global_dwell_heatmap(res), "plotly")
})

test_that("dwell store option and reader", {
  dir <- withr::local_tempdir()
  f <- file.path(dir, "coef.fst")
  fst::write_fst(data.frame(Run = c("SRR1", "SRR1"), window = c("EPA", "w10_5"), offset = 0L,
                            codon = "TGG", beta = 1, se = 0.1), f)
  expect_null(global_dwell_path("x", option = NULL))
  expect_null(global_dwell_path("x", option = dir))
  expect_equal(global_dwell_path("x", option = f), f)
  expect_null(global_dwell_path("y", option = c(x = f)))
  d <- global_dwell_read(f)
  expect_equal(d$window, "EPA")
})
