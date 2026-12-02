# Study-paired two-group comparisons (builder M, task 2): constructed examples with known answers.
test_that("paired study test: per-study differences, signed-rank only from 6 studies", {
  # 8 studies; in each the group is exactly 2x the rest (log2 difference 1); 3 libraries per side
  study <- rep(paste0("S", 1:8), each = 3)
  base <- rep(c(1, 2, 4, 8, 16, 32, 64, 128), each = 3) * rep(c(0.9, 1, 1.1), 8)
  r <- RiboCrypt:::megabrowser_paired_study_test(2 * base, base, study, study, transform = log2)
  expect_equal(r$Paired_studies, 8L); expect_equal(r$Study_difference, 1)
  expect_equal(r$P, suppressWarnings(stats::wilcox.test(rep(1, 8), mu = 0, exact = FALSE)$p.value))
  expect_lt(r$P, 0.05)
  # 5 studies: effect size only
  keep <- study %in% paste0("S", 1:5)
  r5 <- RiboCrypt:::megabrowser_paired_study_test(2 * base[keep], base[keep], study[keep], study[keep], transform = log2)
  expect_equal(r5$Paired_studies, 5L); expect_equal(r5$Study_difference, 1); expect_true(is.na(r5$P))
  # groups in different studies: nothing pairs
  r0 <- RiboCrypt:::megabrowser_paired_study_test(1:6, 7:12, rep("A", 6), rep("B", 6))
  expect_equal(r0$Paired_studies, 0L); expect_true(is.na(r0$Study_difference) && is.na(r0$P))
  # a study whose median ratio is 0 has no log ratio and does not pair
  rz <- RiboCrypt:::megabrowser_paired_study_test(c(0, 0, 0, 4), c(1, 1, 1, 2), c("A", "A", "A", "B"), c("A", "A", "A", "B"), transform = log2)
  expect_equal(rz$Paired_studies, 1L); expect_equal(rz$Study_difference, 1)
})

test_that("a study effect is not a group effect: library-level rank test would call it, the paired test does not", {
  # Group G lives mostly in high-ratio studies; inside every study G equals the rest.
  set.seed(4)
  study <- rep(paste0("S", 1:10), each = 20)
  level <- rep(2^seq(-3, 3, length.out = 10), each = 20)
  ratio <- level * exp(rnorm(200, 0, 0.1))
  in_g <- unlist(lapply(1:10, function(i) seq_len(20) <= c(2, 2, 2, 2, 2, 18, 18, 18, 18, 18)[i]))
  lib_p <- suppressWarnings(stats::wilcox.test(ratio[in_g], ratio[!in_g])$p.value)
  expect_lt(lib_p, 1e-6)                                                  # the old test
  t <- RiboCrypt:::megabrowser_translon_test(ratio[in_g], ratio[!in_g], study[in_g], study[!in_g])
  expect_equal(t$Paired_studies, 10L)
  expect_gt(t$P, 0.05); expect_lt(abs(t$Study_log2_difference), 0.15)
  expect_gt(t$Rank_biserial, 0.5)                                         # descriptive library effect stays visible
})

test_that("translon statistics: P is study-paired, BH over all rows, no P without studies", {
  mk <- function(shift) data.table::rbindlist(lapply(1:8, function(s) data.table::data.table(
    Pair = "R1/R2", Run = paste0("s", s, "_", 1:4), Group = rep(c("A", "B"), each = 2), Study = paste0("S", s),
    Ratio = s * c(shift, shift * 1.1, 1, 1.1))))
  stats <- RiboCrypt:::megabrowser_translon_stats(mk(4))
  expect_equal(stats$Paired_studies, c(8L, 8L))
  expect_equal(stats$Study_log2_difference, c(2, -2))
  expect_true(all(stats$P < 0.05)); expect_equal(stats$BH, stats::p.adjust(stats$P, "BH"))
  plain <- mk(4)[, Study := NULL]
  expect_true(all(is.na(RiboCrypt:::megabrowser_translon_stats(plain)$P)))
  dens <- matrix(c(4, 2, 2, 2), 2, 2, dimnames = list(c("a", "b"), c("R1", "R2")))
  pairs <- data.table::data.table(Pair = "R1/R2", Numerator = "R1", Denominator = "R2", Numerator_label = "u", Denominator_label = "c")
  r <- RiboCrypt:::megabrowser_translon_ratios(dens, pairs, list(A = 1, B = 2), study = c(a = "P1", b = "P2"))
  expect_equal(r$Study, c("P1", "P2")); expect_equal(r$Ratio, c(2, 1))
})

test_that("study ids of the megabrowser metadata are found from runIDs or a study column", {
  meta <- data.table::data.table(Run = c("a", "b"), grouping = c("x", "y"))
  expect_null(RiboCrypt:::megabrowser_run_studies(meta, c("a", "b")))
  data.table::setattr(meta, "runIDs", data.table::data.table(Run = c("b", "a"), BioProject = c("P2", "P1")))
  expect_identical(RiboCrypt:::megabrowser_run_studies(meta, c("a", "b")), c(a = "P1", b = "P2"))
  meta2 <- data.table::data.table(Run = c("a", "b"), BioProject = c("P1", "P2"))
  expect_identical(RiboCrypt:::megabrowser_run_studies(meta2, "b"), c(b = "P2"))
})
