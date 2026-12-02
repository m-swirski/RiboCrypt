# Study-aware cluster x metadata enrichment (builder M, review proposal 1): constructed examples with known answers.
study_fixture <- function() {
  # Term A: ONE study with 40 libraries, all in cluster 1 (library-level "enrichment", one study).
  # Term B: 8 studies x 2 libraries, all in cluster 2 (a real, replicated association).
  # Term C: 8 studies x 2 libraries, one library in each cluster (no association).
  term <- c(rep("A", 40), rep("B", 16), rep("C", 16))
  study <- c(rep("S0", 40), rep(paste0("SB", 1:8), each = 2), rep(paste0("SC", 1:8), each = 2))
  cluster <- c(rep(1L, 40), rep(2L, 16), rep(1:2, 8))
  list(term = term, study = study, cluster = cluster)
}

test_that("one large study does not make an enrichment; replicated studies do", {
  f <- study_fixture()
  e <- RiboCrypt:::megabrowser_study_enrichment(f$term, f$cluster, f$study)
  expect_equal(nrow(e), 6L)
  a1 <- e[Term == "A" & Cluster == "1"]; b2 <- e[Term == "B" & Cluster == "2"]; c1 <- e[Term == "C" & Cluster == "1"]
  # A: 40 libraries, 1 study -> effect shown, not tested, not supported
  expect_equal(a1$Libraries, 40L); expect_equal(a1$Studies_term, 1L); expect_equal(a1$Largest_study_pct, 100)
  expect_true(is.na(a1$P)); expect_false(a1$Supported)
  expect_equal(a1$Share_term_pct, 100)
  expect_equal(a1$Share_other_pct, 100 * (8 * 0 + 8 * 0.5) / 16)     # 16 other units: B = 0, C = 0.5
  # B: 8 studies, every study 100 % in cluster 2; others: A = 0 (1 unit), C = 0.5 (8 units)
  expect_equal(b2$Studies_term, 8L); expect_equal(b2$Studies, 8L); expect_equal(b2$Largest_study_pct, 100 * 2 / 16)
  expect_equal(b2$Share_term_pct, 100); expect_equal(b2$Share_other_pct, 100 * (0 + 8 * 0.5) / 9)
  expect_equal(b2$Difference_pp, 100 - 100 * 4 / 9)
  expect_true(b2$Supported); expect_lt(b2$BH, 0.01)
  # C: 50 % everywhere: every unit has the same share, the difference to the other units is small and not significant at 5 % after BH
  expect_equal(c1$Share_term_pct, 50)
  # the P value is the Wilcoxon rank-sum over study x term units
  units <- unique(data.frame(study = f$study, term = f$term))
  share2 <- vapply(seq_len(nrow(units)), function(i) mean(f$cluster[f$study == units$study[i] & f$term == units$term[i]] == 2L), numeric(1))
  ref <- suppressWarnings(stats::wilcox.test(share2[units$term == "B"], share2[units$term != "B"], exact = FALSE)$p.value)
  expect_equal(b2$P, ref, tolerance = 1e-10)
  refc <- suppressWarnings(stats::wilcox.test(share2[units$term == "C"], share2[units$term != "C"], exact = FALSE)$p.value)
  expect_equal(e[Term == "C" & Cluster == "2"]$P, refc, tolerance = 1e-10)
  # BH is over all tested cells
  expect_equal(e$BH, stats::p.adjust(e$P, "BH"))
})

test_that("null data: study-driven clusters give no calls, although library counts would", {
  # 60 studies x 10 libraries; each study sits in ONE random cluster (the review's finding: clusters are studies);
  # term is assigned per study at random, so there is no term x cluster association by construction.
  set.seed(11)
  study <- rep(paste0("S", 1:60), each = 10)
  cl <- rep(sample(1:3, 60, replace = TRUE), each = 10)
  term <- rep(sample(c("T1", "T2", "T3", "T4"), 60, replace = TRUE), each = 10)
  e <- RiboCrypt:::megabrowser_study_enrichment(term, cl, study)
  expect_equal(sum(e$BH < 0.05, na.rm = TRUE), 0L)
  lib <- suppressWarnings(stats::chisq.test(table(term, cl)))$stdres
  expect_gt(sum(abs(lib) > 3), 0L)        # the old library-level statistic calls cells on the same data
})

test_that("cells with fewer than 3 studies are not tested; positive cells need 3 studies in the cell", {
  term <- c(rep("few", 6), rep("many", 12), rep("rest", 12))
  study <- c(rep(c("a", "b"), each = 3), rep(paste0("m", 1:4), each = 3), rep(paste0("r", 1:4), each = 3))
  cluster <- c(rep(1L, 6), rep(1L, 3), rep(2L, 9), rep(2L, 12))
  e <- RiboCrypt:::megabrowser_study_enrichment(term, cluster, study)
  expect_true(all(is.na(e[Term == "few"]$P))); expect_false(any(e[Term == "few"]$Supported))
  m1 <- e[Term == "many" & Cluster == "1"]               # positive effect resting on 1 of 4 studies
  expect_equal(m1$Studies, 1L); expect_gt(m1$Difference_pp, -100); expect_false(m1$Supported && m1$Difference_pp > 0)
  expect_true(e[Term == "rest" & Cluster == "2"]$Supported)
  withr::with_options(list(RiboCrypt.megabrowser_min_studies = 2L), expect_identical(RiboCrypt:::megabrowser_min_studies(), 2L))
})

test_that("without study ids only the pooled library share difference is given", {
  f <- study_fixture()
  e <- RiboCrypt:::megabrowser_study_enrichment(f$term, f$cluster, NULL)
  expect_true(all(is.na(e$P))); expect_false(any(e$Supported))
  a1 <- e[Term == "A" & Cluster == "1"]
  expect_equal(a1$Share_term_pct, 100); expect_equal(a1$Share_other_pct, 100 * 8 / 32)
})

test_that("allsamples_meta_stats returns the study-aware effect, without the '/3' rule or a chi-squared residual", {
  f <- study_fixture()
  meta <- data.table::data.table(Run = paste0("R", seq_along(f$term)), grouping = f$term, cluster = f$cluster)
  data.table::setattr(meta, "runIDs", data.table::data.table(Run = meta$Run, BioProject = f$study))
  data.table::setattr(meta, "xlab", "CELL_LINE Clusters (K-means)"); data.table::setattr(meta, "ylab", "Enrichment")
  stats <- suppressMessages(RiboCrypt:::allsamples_meta_stats(meta))
  expect_equal(dim(stats), c(3L, 2L))
  expect_equal(stats["B", "2"], 100 - 100 * 4 / 9)
  expect_equal(stats["A", "1"], 75)
  expect_identical(attr(stats, "tooltip"), "Difference (pp): ")
  cells <- attr(stats, "cells")
  expect_true(all(c("Studies_term", "Largest_study_pct", "BH", "Supported") %in% names(cells)))
  p <- suppressMessages(RiboCrypt:::allsamples_enrich_bar_plotly(stats))
  expect_match(p$x$layout$yaxis$title, "percentage points")
  expect_null(p$x$layout$shapes)                                     # no fixed +-3 line
  colors <- unlist(lapply(p$x$data, function(tr) rep_len(tr$marker$color, length(tr$x))))
  cats <- unlist(lapply(p$x$data, function(tr) tr$x))
  expect_true(all(colors[cats == "A"] == "#d0d0d0"))                 # one study: grey
  expect_true(any(colors[cats == "B"] != "#d0d0d0"))
  text <- unlist(lapply(p$x$data, `[[`, "text"))
  expect_true(any(grepl("Studies: 1/1 \\(fewer than 3: not tested\\)", text)))
  expect_true(any(grepl("Largest study: 100 % of these samples", text)))
  expect_true(any(grepl("BH: ", text)))
  expect_match(p$x$layout$annotations[[1]]$text, "Unit = study")
  dt <- RiboCrypt:::allsamples_meta_stats_shiny(stats)
  expect_s3_class(dt, "datatables")
  expect_true("Difference (pp)" %in% names(dt$x$data))
})

test_that("blank and missing metadata terms do not break the enrichment (Factor enrichment, UI test 2026-12-02)", {
  term <- c("a", "", NA, "a", "b", "")
  cluster <- factor(c(1, 2, 1, 2, 1, 2))
  study <- c("s1", "s2", "s1", "s3", "s4", "s5")
  res <- suppressWarnings(RiboCrypt:::megabrowser_study_enrichment(term, cluster, study))
  expect_equal(nrow(res), 3L * 2L)   # terms "", "a", "b" x 2 clusters
  blank <- res[Term == "" & Cluster == "2"]
  expect_equal(blank$Libraries, 2L)
  expect_equal(blank$Studies, 2L)
  expect_true(is.finite(blank$Share_term_pct))
  meta <- data.table::data.table(Run = paste0("r", 1:6), grouping = term, cluster = cluster)
  attr(meta, "runIDs") <- data.table::data.table(Run = meta$Run, BioProject = study)
  stats <- suppressWarnings(RiboCrypt:::allsamples_meta_stats(meta))
  expect_true("" %in% rownames(stats))
})
