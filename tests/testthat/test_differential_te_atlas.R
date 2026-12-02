# The private TE atlas source of the Differential page: nothing is read without the unlock.
fake_release <- function(env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  dir.create(file.path(dir, "fit_cache"))
  writeLines('{"build_key": "dummy-build"}', file.path(dir, "release.json"))
  tab <- data.frame(gene_id = paste0("G", 1:6), symbol = paste0("SYM", 1:6), RNA_log2FC = c(1, 0, 1, 1, 0, 0), Ribo_log2FC = c(1, 1, 2, 0, 0, 0),
                    deltaTE = c(0, 1, 1, -1, 0, 0), SE = 0.2, pvalue = c(.9, .001, .001, .001, .9, .9), FDR = c(.9, .01, .01, .01, .9, .9),
                    RNA_FDR = c(.01, .9, .01, .01, .9, .9), Ribo_FDR = c(.01, .01, .01, .9, .9, .9), mean_RNA = 100, mean_Ribo = 50)
  saveRDS(list(table = tab, units = data.frame(study = "DUMMY1", condition = rep(c("WT", "KD"), each = 3)), reference = "WT", comparison = "KD",
               descriptive = FALSE, paired = FALSE, normalization = "n", regions = "r", model = "dummy model"), file.path(dir, "fit_cache", "abc123.rds"))
  withr::local_options(list(RiboCrypt.product_cache_mb = runif(1, 100, 200)), .local_envir = env)
  dir
}

test_that("locked: the release is neither listed nor read", {
  dir <- fake_release()
  expect_error(differential_te_atlas_contrasts(dir), "custom access only")
  expect_error(differential_te_atlas_contrasts(dir, allow = FALSE), "custom access only")
  expect_error(differential_te_atlas_results(dir, "abc123"), "Custom access only")
  expect_true(rc_products("te_atlas_contrasts")$private)
})

test_that("unlocked: contrasts map onto the result layout with the regulation classes", {
  dir <- fake_release()
  a <- differential_te_atlas_contrasts(dir, allow = TRUE)
  expect_identical(a$key, "abc123")
  expect_identical(c(a$comparison, a$reference, a$study), c("KD", "WT", "DUMMY1"))
  expect_true(a$tested)
  r <- differential_te_atlas_results(dir, "abc123", allow = TRUE)
  expect_identical(rc_product_schema_check(r$results, rc_products("differential_results")$schema), "")
  expect_setequal(r$results$measure, c("rna", "ribo", "te"))
  expect_identical(r$results[measure == "te", class], c("Forwarded", "Translation", "Intensified", "Buffered", "No change", "No change"))
  expect_identical(r$index[measure == "te", c(n_cmp, n_ref)], c(3L, 3L))
  w <- differential_wide(r$results)
  expect_false(is.null(differential_plot_2d(w, "rna", "ribo")))
  # the listing is keyed by the release build key
  expect_match(differential_te_atlas_key(dir), "^dummy-build ")
})

test_that("the module offers the private source only through the gate", {
  src <- gsub("[[:space:]]+", "", paste(deparse(differential_server), collapse = ""))
  expect_match(src, 'experimental_feature_enabled(session,"translation")', fixed = TRUE)
  expect_match(src, 'differential_te_atlas_results(te_atlas_dir,input$atlas_contrast,allow=atlas_ok())', fixed = TRUE)
  expect_true("translation" %in% rc_experimental_features())
  html <- as.character(differential_ui("de"))
  expect_false(grepl('value="atlas"', html, fixed = TRUE))  # not a choice of the static (locked) UI
})
