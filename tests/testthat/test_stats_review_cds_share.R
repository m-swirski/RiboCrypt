test_that("CDS share comparison reports the effect size and corrects for the number of groups", {
  share <- c(stats::setNames(seq(0.20, 0.29, length.out = 10), paste0("c", 1:10)),
             stats::setNames(seq(0.60, 0.69, length.out = 10), paste0("a", 1:10)),
             stats::setNames(seq(0.21, 0.30, length.out = 10), paste0("b", 1:10)),
             z1 = 0.9)
  groups <- list(control = paste0("c", 1:10), A = paste0("a", 1:10), B = paste0("b", 1:10), single = "z1")
  st <- RiboCrypt:::megabrowser_cds_share_stats(share, groups)
  expect_named(st, c("group", "libraries", "median_cds_share", "difference_vs_reference", "paired_studies", "study_difference",
                     "p_vs_reference", "p_adjusted_BH", "reference"))
  expect_true(is.na(st$difference_vs_reference[1]) && is.na(st$p_vs_reference[1]) && is.na(st$p_adjusted_BH[1]))
  expect_equal(st$difference_vs_reference[2], 0.4)
  expect_equal(st$difference_vs_reference[3], 0.01)
  # without study ids there is no test at all (libraries are not replicates): effect sizes only
  expect_true(all(is.na(st$p_vs_reference)) && all(is.na(st$p_adjusted_BH)))
  # with studies: 10 studies, each with one control, one A and one B library -> paired over studies
  study <- stats::setNames(rep(paste0("S", 1:10), 3), c(paste0("c", 1:10), paste0("a", 1:10), paste0("b", 1:10)))
  sp <- RiboCrypt:::megabrowser_cds_share_stats(share, groups, study = study)
  expect_equal(sp$paired_studies, c(NA, 10L, 10L, 0L))
  expect_equal(sp$study_difference[2:3], c(0.4, 0.01))
  ref <- suppressWarnings(stats::wilcox.test(unname(share[paste0("a", 1:10)] - share[paste0("c", 1:10)]), mu = 0, exact = FALSE)$p.value)
  expect_equal(sp$p_vs_reference[2], signif(ref, 3))
  expect_true(is.na(sp$p_vs_reference[4]))                       # one library, no shared study
  expect_equal(sp$p_adjusted_BH[2:3], signif(stats::p.adjust(sp$p_vs_reference[2:3], "BH"), 3), tolerance = 0.01)
  # another reference group
  st2 <- RiboCrypt:::megabrowser_cds_share_stats(share, groups, reference = "A")
  expect_equal(st2$difference_vs_reference[1], -0.4)
  expect_true(is.na(st2$difference_vs_reference[2]))
})
