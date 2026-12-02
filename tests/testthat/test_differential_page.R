# Differential tab: static UI contract (workflow spec T13, naming contract) and summary helpers
test_that("the Differential tab holds the study-contrast module and no Welch gene button", {
  html <- as.character(global_ui("global"))
  expect_match(html, 'data-value="Library metrics"', fixed = TRUE)
  expect_match(html, 'data-value="Differential"', fixed = TRUE)
  expect_match(html, 'id="global-de-plot"', fixed = TRUE)
  expect_match(html, 'id="global-groups_ui"', fixed = TRUE)
  expect_false(grepl("global-run_genes", html, fixed = TRUE))
  expect_false(grepl("Welch", html, fixed = TRUE))
  # naming contract: Update plot, Selection groups, Download
  expect_match(html, "Update plot", fixed = TRUE)
  expect_match(html, "Selection groups", fixed = TRUE)
  expect_false(grepl("Subset groups", html, fixed = TRUE))
  # views and the options drawer
  for (v in c("volcano", "ma", "2d", "3d")) expect_match(html, sprintf('value="%s"', v), fixed = TRUE)
  expect_match(html, "rc-page-settings", fixed = TRUE)
  expect_match(html, "Samples and model", fixed = TRUE)
})

test_that("the old Differential expression entry redirects to the Global page", {
  expect_identical(rc_legacy_tab("Differential expression"), "global")
  expect_identical(rc_legacy_tab("DEG"), "global")
})

test_that("summary line states arms, tests and missing replicates", {
  rows <- data.table::data.table(measure = c("rna", "te", "disome"), kind = c("modality", "ratio", "modality"), n_cmp = c(3L, 3L, 1L), n_ref = c(3L, 2L, 2L),
                                 tested = c(TRUE, TRUE, FALSE), n_genes = c(12000L, 9000L, 8000L), n_sig = c(250L, 40L, NA), design = "~0 + group",
                                 batch = FALSE, fit_type = "deseq2:parametric", stat_scale = c(1.02, 1.9, NA), note = c("", "", "no replicates"))
  txt <- as.character(shiny::tagList(differential_summary_tags(rows)))
  expect_match(txt, "3 vs 3 libraries", fixed = TRUE)
  expect_match(txt, "250 of 12,000 genes at FDR 5%", fixed = TRUE)
  expect_match(txt, "no replicates: effect sizes only, no p-values", fixed = TRUE)
  expect_match(txt, "Wald statistic scale of TE is 1.90", fixed = TRUE)
  expect_match(txt, "Model: deseq2; design ~0 + group", fixed = TRUE)
  expect_match(txt, "interaction tests", fixed = TRUE)
  # few replicates with the DESeq2 backend: the caution is shown (ratio wording when a ratio is among them)
  expect_match(txt, "Fewer than 4 replicates per group: the interaction (ratio) test is optimistic", fixed = TRUE)
  expect_null(differential_small_n_note(data.table::copy(rows)[, `:=`(n_cmp = 5L, n_ref = 6L)]))
  expect_null(differential_small_n_note(data.table::copy(rows)[, fit_type := "edger4:edger4"]))
  expect_match(as.character(differential_small_n_note(rows[measure == "rna"])), "the Wald test is optimistic", fixed = TRUE)
})

test_that("badge of a live custom contrast and of a precomputed table", {
  live <- as.character(rc_product_badge(list(id = "differential_custom", source = "live", status = "custom", reason = "custom contrast",
                                             built_at = NA, path = NA, seconds = NA_real_)))
  expect_match(live, "computed live: custom contrast", fixed = TRUE)
  pre <- as.character(rc_product_badge(list(id = "differential_index", key = "s", source = "precomputed", status = "hit", reason = "",
                                            built_at = "2026-12-01 23:59:00 UTC", path = "x", seconds = 0.01)))
  expect_match(pre, "precomputed 2026-12-01", fixed = TRUE)
})
