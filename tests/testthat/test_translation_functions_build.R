library(testthat)

test_that("term tier boundaries follow the held-out AUROC thresholds", {
  expect_equal(RiboCrypt:::tfb_term_tier(c(0.95, 0.8, 0.75, 0.7, 0.69, NA)),
               c("predictable", "moderate", "moderate", "moderate", "not_scored", "not_scored"))
})

test_that("evidence tiers nest robust < te_specific < primary < exploratory", {
  tier <- RiboCrypt:::tfb_evidence_tier(
    is_member      = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE),
    TE_percentile  = c(0.999, 0.999, 0.995, 0.97, 0.999, 0.995, 0.90, 0.5),
    top_1_percent  = c(TRUE, TRUE, TRUE, FALSE, TRUE, NA, NA, FALSE),
    coherence_pass = c(TRUE, TRUE, TRUE, TRUE, FALSE, NA, NA, FALSE),
    RNA_percentile = c(0.2, 0.4, 0.9, 0.1, 0.1, 0.5, 0.5, 0.1),
    all_models_pass = c(TRUE, FALSE, TRUE, NA, TRUE, NA, NA, NA))
  expect_equal(tier, c("robust", "te_specific", "primary", "exploratory",
                       "exploratory", "known_recovered", "known_not_recovered", NA))
})

test_that("held-out member percentile equals a brute-force rescoring", {
  set.seed(3)
  x <- matrix(rnorm(40 * 12), 40)
  w <- abs(stats::cor(t(x)))
  seeds <- c(2L, 5L, 9L, 17L, 30L)
  got <- RiboCrypt:::tfb_heldout_percentile(w, seeds)
  deg <- rowSums(w)
  brute <- vapply(seeds, function(j) {
    rest <- setdiff(seeds, j)
    score <- rowSums(w[, rest, drop = FALSE]) / deg
    neg <- setdiff(seq_len(40), seeds)
    mean((score[neg] < score[j]) + 0.5 * (score[neg] == score[j]))
  }, numeric(1))
  expect_equal(got, brute, tolerance = 1e-12)
})

# Hand-made term tree: P (parent) holds all of C (child); S overlaps C at Jaccard 0.5 (boundary);
# U unrelated. Gene g9 is in no term at all.
toy_memberships <- function() {
  data.frame(
    GO_ID = c(rep("C", 5), rep("P", 8), rep("S", 4), rep("U", 3)),
    gene_id = c("g1", "g2", "g3", "g4", "g5",
                "g1", "g2", "g3", "g4", "g5", "g6", "g7", "g10",
                "g1", "g2", "g3", "g8",
                "g11", "g12", "g13"),
    stringsAsFactors = FALSE)
}

test_that("novelty classes on a hand-made term tree", {
  m <- toy_memberships()
  pairs <- data.frame(gene_id = c("g1", "g6", "g8", "g9", "g11"),
                      GO_ID = rep("C", 5), stringsAsFactors = FALSE)
  cls <- RiboCrypt:::tfb_novelty_class(pairs, m, annotated_genes = paste0("g", c(1:8, 10:13)))
  expect_equal(cls, c("known_member", "novel_refines_broader", "novel_similar_term",
                      "novel_unannotated_gene", "novel_new"))
  # containment threshold: P holds 100% of C, but C holds only 5/8 of P
  cls_p <- RiboCrypt:::tfb_novelty_class(data.frame(gene_id = "g8", GO_ID = "P"), m,
                                         annotated_genes = paste0("g", 1:13))
  expect_equal(cls_p, "novel_new")
})

test_that("term clusters group terms with member Jaccard >= 0.5", {
  m <- toy_memberships()
  cl <- RiboCrypt:::tfb_term_clusters(m, terms = c("C", "P", "S", "U"),
                                      auroc = c(0.9, 0.85, 0.95, 0.81))
  expect_equal(cl$term_cluster[cl$GO_ID == "C"], cl$term_cluster[cl$GO_ID == "P"])
  expect_false(cl$term_cluster[cl$GO_ID == "U"] == cl$term_cluster[cl$GO_ID == "C"])
  expect_equal(sum(cl$cluster_representative), length(unique(cl$term_cluster)))
})

test_that("partners_in_term counts term members among the strongest partners", {
  m <- toy_memberships()
  nb <- data.frame(query = c("g6", "g6", "g6", "g1", "g1"),
                   gene_id = c("g1", "g2", "g11", "g2", "g6"), stringsAsFactors = FALSE)
  pairs <- data.frame(gene_id = c("g6", "g1", "g13"), GO_ID = c("C", "C", "C"),
                      stringsAsFactors = FALSE)
  r <- RiboCrypt:::tfb_partners_in_term(pairs, nb, m, n_universe = 13, n_top = 2L)
  expect_equal(r$partners_in_term, c(2L, 1L, 0L))
  expect_equal(r$partners_expected, rep(2 * 5 / 12, 3))
})

test_that("row order puts better tiers first", {
  o <- RiboCrypt:::tfb_row_order(c("exploratory", "robust", "primary", "robust"),
                                 c(0.9, 0.1, 0.5, 0.3), c(0.1, 0.1, 0.1, 0.1))
  expect_equal(o, c(4L, 2L, 3L, 1L))
})
