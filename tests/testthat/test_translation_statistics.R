# Statistics products (redesign steps 3 and P4/P5): random-set z, BH q, tier calibration, per-gene contrasts, Card D.

test_that('random-set z: closed-form mean and variance equal a sampling simulation; members NA', {
  set.seed(7); N <- 40; W <- abs(matrix(rnorm(N * N), N)); W <- (W + t(W)) / 2
  M <- matrix(0, N, 2); M[1:5, 1] <- 1; M[6:15, 2] <- 1
  r <- tfb_random_set_z(W, M)
  expect_true(all(is.na(r$z[1:5, 1]))); expect_true(all(is.na(r$z[6:15, 2]))); expect_false(anyNA(r$z[16:N, ]))
  i <- 30; sims <- replicate(2000, sum(W[i, sample(setdiff(seq_len(N), i), 10)]))
  Ti <- sum(W[i, 6:15]); mu <- (sum(W[i, ]) - W[i, i]) / (N - 1)
  expect_equal(10 * mu, mean(sims), tolerance = 0.02)
  expect_equal((Ti - 10 * mu) / r$z[i, 2], sd(sims), tolerance = 0.05)
  expect_equal(r$p, pnorm(r$z, lower.tail = FALSE))
  q <- tfb_bh_matrix(r$p); o <- order(r$p[!is.na(r$p)])
  expect_false(is.unsorted(q[!is.na(q)][o])); expect_true(all(q >= r$p, na.rm = TRUE))
})

test_that('tier calibration counts equal a manual count', {
  t <- data.frame(GO_ID = c('A', 'A', 'B', 'B'), top_1_percent = TRUE, coherence_pass = c(TRUE, TRUE, FALSE, TRUE),
                  RNA_percentile = c(.2, .9, .1, .4), later_annotation_addition = c(TRUE, FALSE, TRUE, FALSE))
  pt <- data.frame(n_candidates = c(100, 100), n_later_additions = c(1, 1), RNA_top1_count = c(2, 2), RNA_top1_later_hits = c(1, 0))
  cal <- tfb_tier_calibration(t, pt)
  expect_identical(cal$tier, c('robust', 'te_specific', 'primary', 'te_top_1_percent', 'rna_top_1_percent'))
  expect_identical(cal$n_predictions_old_labels, c(NA, 2L, 3L, 4L, 4L)); expect_identical(cal$n_later_annotated, c(NA, 1L, 1L, 2L, 1L))
  expect_equal(cal$baseline_rate[1], 0.01); expect_equal(cal$fold_over_baseline[2], 50)
  expect_match(translation_tier_calibration_text(as.data.frame(cal), 'robust'), 'Not calibrated', fixed = TRUE)
  expect_match(translation_tier_calibration_text(as.data.frame(cal), 'primary'), '1 (33.33%)', fixed = TRUE)
})

stat_contrast_dir <- function() {
  d <- fn_fixture_dir()
  ids <- c('ENSG00000128272', 'ENSG00000070669', 'ENSG00000135069')
  res <- lapply(1:3, function(k) list(table = data.frame(gene_id = ids, RNA_log2FC = k * c(.1, .2, .3), Ribo_log2FC = k * c(1, .2, -.3),
      deltaTE = k * c(.9, 0, -.6), mean_RNA = 10, mean_Ribo = 5), units = data.frame(condition = c('WT', 'WT', 'KO')),
    reference = 'WT', comparison = 'KO'))
  audit <- data.frame(study = c('S1', 'S2', 'S3'), context = c('__all__', 'HeLa', '__all__'), cache_key = c('k1', 'k2', 'k3'))
  g <- tfb_gene_contrasts(res, audit)
  fst::write_fst(g, file.path(d, 'gene_contrasts.fst')); fst::write_fst(tfb_gene_index(g$gene_id), file.path(d, 'gene_contrasts_index.fst'))
  data.table::fwrite(tfb_tier_calibration(data.frame(GO_ID = 'A', top_1_percent = TRUE, coherence_pass = TRUE, RNA_percentile = .1, later_annotation_addition = TRUE),
                                          data.frame(n_candidates = 10, n_later_additions = 1, RNA_top1_count = 1, RNA_top1_later_hits = 0)),
                     file.path(d, 'tier_calibration.csv'))
  d
}

test_that('gene contrasts: index ranges return exactly the gene rows, largest |deltaTE| first', {
  d <- stat_contrast_dir(); on.exit(unlink(d, recursive = TRUE))
  z <- translation_gene_contrasts(d, 'ENSG00000135069')
  expect_identical(unique(z$gene_id), 'ENSG00000135069'); expect_identical(z$study, c('S3', 'S2', 'S1'))
  expect_identical(z$n_comparison, rep(1L, 3)); expect_identical(z$n_reference, rep(2L, 3))
  expect_identical(nrow(translation_gene_contrasts(d, 'ENSG00000000000')), 0L)
  expect_null(translation_gene_contrasts(tempfile(), 'ENSG00000135069'))
  g <- fst::read_fst(file.path(d, 'gene_contrasts.fst')); i <- fst::read_fst(file.path(d, 'gene_contrasts_index.fst'))
  for (k in seq_len(nrow(i))) expect_true(all(g$gene_id[i$from[k]:i$to[k]] == i$gene_id[k]))
  expect_identical(sum(i$to - i$from + 1L), nrow(g))
  expect_identical(translation_gene_contrasts_display(z)$Context, c('all contexts', 'HeLa', 'all contexts'))
})

test_that('Gene card D lists precomputed contrasts and a row opens the contrast with arms preselected', {
  d <- stat_contrast_dir(); on.exit(unlink(d, recursive = TRUE))
  shiny::testServer(fn_data_module, args = list(browser_options = c(translation_data_dir = d)), {
    session$setInputs(species = 'Homo sapiens', mode = 'gene', gene = fn_atf4)
    expect_identical(srv$gene_contrasts()$study, c('S3', 'S2', 'S1'))
    expect_match(output$gene_contrasts_frame$html, 'Largest translational changes', fixed = TRUE)
    session$setInputs(gene_contrasts_rows_selected = 2L)
    expect_identical(srv$preselect$context, 'HeLa'); expect_identical(srv$preselect$reference, 'WT'); expect_identical(srv$preselect$comparison, 'KO')
    session$setInputs(mode = 'atlas')
    expect_match(as.character(translation_methods_card(NULL, translation_tier_calibration(d))), 'Tier calibration', fixed = TRUE)
  })
})

test_that('older release without statistics: no Card D, no calibration', {
  d <- fn_fixture_dir(); on.exit(unlink(d, recursive = TRUE))
  expect_null(translation_tier_calibration(d)); expect_null(translation_gene_contrasts(d, fn_atf4))
  expect_false(grepl('Tier calibration', as.character(translation_methods_card(NULL, NULL)), fixed = TRUE))
})
