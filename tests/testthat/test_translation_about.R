# About tab of the Translation page: facts come from the release files, missing fields show '-'.

about_release <- function() list(
  source_created = '2026-12-02T03:40:10.035000+00:00', TE_checks_passed = 22L, prepared_UTC = '2026-12-02T04:05:44Z',
  validation = list(validation = 'passed'), go_snapshot = 'org.Xx.eg.db 9.9.9',
  function_build = list(build_utc = '2026-12-12T13:38:51Z'), statistics_build = list(build_utc = '2026-12-12T13:53:02Z'))
about_manifest <- function() list(go_snapshot = 'org.Xx.eg.db 9.9.9', n_terms_scored = list(predictable = 312L, moderate = 951L),
  files = list(list(file = 'function_terms.fst', rows = 6272L), list(file = 'gene_summary.fst', rows = 10495L)),
  tier_counts = list(robust = 83L, te_specific = 1752L, primary = 21094L, exploratory = 140452L))
about_calibration <- function() data.frame(tier = c('robust', 'te_specific', 'primary'), n_predictions_old_labels = c(NA, 579, 10294),
  n_later_annotated = c(NA, 0, 87), hit_rate = c(NA, 0, 0.0084515), baseline_rate = 0.000257, fold_over_baseline = c(NA, 0, 32.85))

about_tile <- function(facts, label) Filter(function(f) identical(f$label, label), facts)[[1]]

test_that('About facts are read from the release files, never fixed in code', {
  f <- translation_about_facts(about_release(), about_manifest(),
    list(species = 'Homo sapiens', genes = 10495L, contexts = 126L, pairs = 1562L),
    c(atlas_pairs = 1562L, studies = 185L), '/x/te_release_test_fn9', go_date = '2025-07-22')
  expect_identical(about_tile(f, 'Genes')$value, '10,495')
  expect_identical(about_tile(f, 'Studies')$value, '185')
  expect_identical(about_tile(f, 'Matched pairs')$value, '1,562')
  expect_identical(about_tile(f, 'GO snapshot')$value, 'org.Xx.eg.db 9.9.9')
  expect_identical(about_tile(f, 'GO snapshot')$sub, 'GO data 2025-07-22')
  expect_identical(about_tile(f, 'GO terms scored')$value, '312'); expect_identical(about_tile(f, 'GO terms scored')$sub, 'of 6,272 tested')
  expect_identical(about_tile(f, 'Analysis date')$value, '2026-12-02')
  expect_identical(about_tile(f, 'Release')$value, 'te_release_test_fn9'); expect_identical(about_tile(f, 'Release')$sub, 'built 2026-12-12')
  expect_identical(about_tile(f, 'Release checks')$value, '22 passed')
  # a release without metadata: every value is '-'
  e <- translation_about_facts()
  expect_true(all(vapply(e, function(x) identical(x$value, '-'), logical(1))))
  expect_null(translation_go_source_date('not a snapshot')); expect_null(translation_go_source_date(NULL))
  expect_null(translation_go_source_date('org.Xx.eg.db 9.9.9'))
})

test_that('About panel: tiles, five pipeline steps, calibrated tier table, contact line, no person names', {
  f <- translation_about_facts(about_release(), about_manifest(), list(species = 'Homo sapiens'), NULL, '/x/r')
  html <- as.character(translation_about_ui(f, about_calibration(), about_manifest()$tier_counts))
  expect_identical(lengths(regmatches(html, gregexpr('class="translation-about-tile( wide)?"', html))), length(f))
  expect_identical(lengths(regmatches(html, gregexpr('class="translation-about-step"', html, fixed = TRUE))), 5L)
  expect_match(html, '0.85%', fixed = TRUE); expect_match(html, '33×', fixed = TRUE); expect_match(html, '21,094', fixed = TRUE)
  expect_match(html, '0.026%', fixed = TRUE)
  expect_match(html, 'contact the RiboCrypt team', fixed = TRUE)
  expect_false(grepl('style ILR|Liu|Cenik|Håkon|Tjeldnes|denois', html, ignore.case = TRUE))
  # older release without calibration: the table still renders, with '-'
  expect_match(as.character(translation_about_tier_table(NULL, NULL)), '<td class="text-end">-</td>', fixed = TRUE)
  m <- as.character(translation_methods_card(NULL, NULL, open = FALSE, footer = FALSE, title = 'Full method text'))
  expect_false(grepl('open', sub('>.*', '', m))); expect_false(grepl('GO snapshot:', m, fixed = TRUE))
})

test_that('About tab is the last tab and renders from a release directory', {
  html <- as.character(translation_body_ui('te'))
  pos <- vapply(c('atlas', 'about'), function(i) regexpr(sprintf('data-value="%s"', i), html, fixed = TRUE)[1], 1)
  expect_true(pos[['about']] > pos[['atlas']])
  expect_match(html, 'te-to_about', fixed = TRUE)
  d <- fn_fixture_dir(); on.exit(unlink(d, recursive = TRUE))
  jsonlite::write_json(about_release(), file.path(d, 'release.json'), auto_unbox = TRUE)
  data.table::fwrite(about_calibration(), file.path(d, 'tier_calibration.csv'))
  shiny::testServer(fn_data_module, args = list(browser_options = c(translation_data_dir = d)), {
    session$setInputs(species = 'Homo sapiens', mode = 'about')
    a <- output$about$html
    expect_match(a, 'Homo sapiens', fixed = TRUE); expect_match(a, '22 passed', fixed = TRUE)
    expect_match(a, basename(normalizePath(d)), fixed = TRUE); expect_match(a, '2026-12-02', fixed = TRUE)
    expect_match(output$methods_card$html, 'Full method text', fixed = TRUE)
    session$setInputs(mode = 'atlas'); expect_error(output$about)
  })
})
