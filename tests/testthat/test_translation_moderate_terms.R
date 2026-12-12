test_that("moderately predictable terms are hidden by default and shown on request", {
  terms <- data.table::data.table(GO_ID = c("GO:1", "GO:2"), term_tier = c("predictable", "moderate"),
                                  term_cluster = c(NA_integer_, NA_integer_))
  scores <- data.table::data.table(gene_id = "G1", symbol = "S1", GO_ID = c("GO:1", "GO:2"),
                                   novelty_class = "novel_new", evidence_tier = "primary",
                                   TE_minus_RNA_percentile = c(.5, .9), TE_mean_abs_rho = c(.3, .4))
  genes <- data.table::data.table(gene_id = "G1", symbol = "S1", n_novel_primary = 1L, n_novel_strict = 1L,
                                  n_known_recovered = 0L, n_scored_member_terms = 0L, TE_sd = 1, TE_sd_percentile = .5,
                                  TE_RNA_sd_ratio = 1, top_partner = NA_character_, top_partner_rho = NA_real_,
                                  n_GO_terms = 0L, go_unannotated = TRUE)
  fn <- list(terms = terms, scores = scores, genes = genes)
  expect_identical(translation_gene_functions(fn, "G1")$GO_ID, "GO:1")
  expect_setequal(translation_gene_functions(fn, "G1", include_moderate = TRUE)$GO_ID, c("GO:1", "GO:2"))
  expect_identical(translation_gene_tiles(fn, "G1")$novel, 1L)
  expect_identical(translation_gene_tiles(fn, "G1", include_moderate = TRUE)$novel, 2L)
  # an explicitly picked moderate term still lists its candidates
  expect_identical(nrow(translation_term_candidates(fn, "GO:2")), 1L)
})
