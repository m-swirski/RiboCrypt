# QA round 4 (2026-12-12) 03: the expected curve states model, fitting cohort, observed cohort, mappers, units.
meta <- list(version = "v118m", organism = "Homo sapiens", annotation = "Ensembl 108 MANE mRNAs (GRCh38)")

test_that("QA4-03: provenance names model, fitting vs observed cohort, mapper modes and units", {
  p <- RiboCrypt:::explain_expected_provenance(meta, list(study = "PRJNA727298-Homo_sapiens", n_libraries = 16L,
                                                          unique = FALSE, dual = FALSE))
  expect_false(p$fitted_here)
  expect_match(p$label, "v118m", fixed = TRUE)
  expect_match(p$label, "Atlas expectation; not fitted to this study", fixed = TRUE)
  expect_match(p$text, "Fitting cohort: merged Homo sapiens atlas (all libraries), unique mappers", fixed = TRUE)
  expect_match(p$text, "Observed: PRJNA727298-Homo_sapiens (16 libraries), all mappers", fixed = TRUE)
  expect_match(p$text, "E was fitted on unique mappers", fixed = TRUE)
  expect_match(p$text, "Units:", fixed = TRUE)
  expect_match(p$text, "MANE", fixed = TRUE)
  u <- RiboCrypt:::explain_expected_provenance(meta, list(study = "S", unique = TRUE))
  expect_false(grepl("E was fitted on", u$text, fixed = TRUE))
  # the atlas track itself is not called "not fitted to this study"
  a <- RiboCrypt:::explain_expected_provenance(meta, list(study = "all_merged-Homo_sapiens", unique = TRUE))
  expect_true(a$fitted_here)
  expect_false(grepl("not fitted", a$label, fixed = TRUE))
  # store meta can state its own cohort
  m2 <- c(meta, list(fit_cohort = "held-out half B", fit_mapper = "all mappers"))
  expect_match(RiboCrypt:::explain_expected_provenance(m2, list(study = "S"))$text, "held-out half B, all mappers", fixed = TRUE)
})

test_that("QA4-03: the E trace carries the provenance as name + hover (was unnamed, hover skipped)", {
  expected <- data.table::data.table(x0 = 1L, x1 = 10L, density = 1, E_shown_total = 10)
  data.table::setattr(expected, "provenance",
                      RiboCrypt:::explain_expected_provenance(meta, list(study = "S", n_libraries = 2L)))
  prof <- data.table::data.table(position = 1:10, count = rep(2, 10))
  p <- plotly::plot_ly(x = 1:10, y = 1:10, type = "scatter", mode = "lines")
  out <- RiboCrypt:::explain_add_expected_traces(list(p), expected, list(prof), TRUE)
  tr <- out[[1]]$x$data[[length(out[[1]]$x$data)]]
  expect_equal(tr$meta$rc_explain, "expected")
  expect_match(tr$name, "not fitted to this study", fixed = TRUE)
  expect_match(tr$hovertemplate, "Fitting cohort", fixed = TRUE)
  expect_false(identical(tr$hoverinfo, "skip"))
})

test_that("QA4-03: settings note says the expectation is an atlas expectation", {
  html <- as.character(RiboCrypt:::explain_fit_note_ui(list(list(meta = meta))))
  expect_match(html, "not fitted to the selected study", fixed = TRUE)
  expect_match(html, "v118m: merged Homo sapiens atlas (all libraries), unique mappers", fixed = TRUE)
})

test_that("QA4-04: status legend says 'understood' = attributed by the model, not mechanism proven", {
  html <- as.character(RiboCrypt:::explain_status_legend_ui(list(status_levels = c("understood", "unknown"))))
  expect_match(html, "attributed by this model", fixed = TRUE)
  expect_match(html, "not a proven mechanism", fixed = TRUE)
})

test_that("QA4-06/10: lane labels carry a full name and their role (used in model / evidence / context)", {
  p <- RiboCrypt:::explain_panel(list(), GenomicRanges::GRangesList(a = GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 10), "+")), "pLDDT", c(0, 100))
  expect_match(p$x$layout$annotations[[1]]$hovertext, "independent evidence, not used in E", fixed = TRUE)
  expect_match(RiboCrypt:::explain_lane_role("Loc"), "Localisation signals (Paralloc): context only", fixed = TRUE)
  expect_match(RiboCrypt:::explain_lane_role("Explain"), "model output", fixed = TRUE)
  expect_match(RiboCrypt:::explain_lane_role("ORFs"), "used in model", fixed = TRUE)
  expect_null(RiboCrypt:::explain_panel(list(), GenomicRanges::GRangesList(a = GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 10), "+")), "", c(0, 1))$x$layout$annotations[[1]]$hovertext)
})
