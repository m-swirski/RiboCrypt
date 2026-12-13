# Agent review reports in the All novel table (Report column + modal). Toy fixture only.
reports_fixture_dir <- function() {
  d <- tempfile('trrep'); dir.create(d)
  file.copy(testthat::test_path('fixtures', 'translation_reports', 'reports_current.csv'), d)
  d
}

test_that('reports dir: option order and sibling of the translation release root', {
  withr::local_options(RiboCrypt.translation_reports_dir = NULL)
  withr::local_envvar(RIBOCRYPT_TRANSLATION_REPORTS_DIR = '', RIBOCRYPT_TRANSLATION_DIR = '')
  expect_identical(translation_reports_dir(c(translation_data_dir = '/x/RiboCrypt_translation/current')),
                   '/x/RiboCrypt_translation/reports')
  expect_identical(translation_reports_dir(c(translation_data_dir = '/x/RiboCrypt_translation/current/')),
                   '/x/RiboCrypt_translation/reports')
  expect_identical(translation_reports_dir(NULL), '')
  withr::local_options(RiboCrypt.translation_reports_dir = '/opt/r')
  expect_identical(translation_reports_dir(c(translation_data_dir = '/x/current')), '/opt/r')
  expect_identical(translation_reports_dir(c(translation_data_dir = '/x/current', translation_reports_dir = '/b')), '/b')
})

test_that('reader: CSV via the current symlink, types, missing dir/file, fst preferred', {
  d <- reports_fixture_dir(); on.exit(unlink(d, recursive = TRUE))
  expect_null(translation_reports_read(''))
  expect_null(translation_reports_read(file.path(d, 'nope')))
  e <- tempfile(); dir.create(e); expect_null(translation_reports_read(e))
  file.rename(file.path(d, 'reports_current.csv'), file.path(d, 'reports_20261213_1000.csv'))
  file.symlink(file.path(d, 'reports_20261213_1000.csv'), file.path(d, 'reports_current.csv'))
  r <- translation_reports_read(d)
  expect_identical(nrow(r), 4L)
  expect_true(all(vapply(r, is.character, logical(1))))
  expect_true(all(translation_report_columns() %in% names(r)))
  expect_false(anyNA(r$confidence))
  expect_match(r$conclusion[1], 'with a comma, and quotes "x".', fixed = TRUE)
  skip_if_not_installed('fst')
  f <- data.table::copy(r)[1:2]; f[, verdict := c('artefact', 'likely')]
  fst::write_fst(f, file.path(d, 'reports_current.fst'))
  expect_identical(translation_reports_read(d)$verdict, c('artefact', 'likely'))
})

test_that('join: exact gene|term, else gene|*, not_reviewed shows as not reviewed', {
  d <- reports_fixture_dir(); on.exit(unlink(d, recursive = TRUE))
  r <- translation_reports_read(d)
  z <- data.table::data.table(gene_id = c('ENSG00000999999', 'ENSG00000128272', 'ENSG00000128272', 'ENSG00000999999', 'ENSG00000555555'),
                              GO_ID = c('GO:0006520', 'GO:0036499', 'GO:0006520', 'GO:1901605', 'GO:0006520'))
  i <- translation_reports_match(z, r)
  expect_identical(r$report_key[i], c('ENSG00000999999|GO:0006520', NA, 'ENSG00000128272|*', NA, NA))
  expect_identical(translation_reports_match(z, NULL), rep(NA_integer_, 5L))
  expect_identical(translation_reports_column(z, r, html = FALSE),
                   c('likely (medium)', 'not yet reviewed', 'possible (low)', 'not yet reviewed', 'not yet reviewed'))
  h <- translation_reports_column(z, r, ns_input = 'translation-report_open')
  expect_match(h[1], '^<button[^>]+verdict-likely')
  expect_match(h[1], 'data-key="ENSG00000999999|GO:0006520"', fixed = TRUE)
  expect_match(h[1], "event.stopPropagation();Shiny.setInputValue('translation-report_open'", fixed = TRUE)
  expect_match(h[1], 'onmousedown="event.stopPropagation();"', fixed = TRUE)
  expect_true(endsWith(h[1], '>likely (medium) &#9656;</button>'))
  expect_false(grepl('<button', h[2], fixed = TRUE))
  expect_match(h[2], 'not yet reviewed', fixed = TRUE)
  # report content never reaches the table cell (only verdict + key)
  expect_false(any(grepl('Toy conclusion', h, fixed = TRUE)))
  expect_identical(translation_reports_column(z[0], r), character())
})

test_that('All novel display: Report column after the gene columns, absent without reports', {
  x <- fn_fixture_dir(); d <- reports_fixture_dir(); on.exit(unlink(c(x, d), recursive = TRUE))
  fn <- translation_functions_read(x); z <- translation_all_novel(fn)
  expect_false('Report' %in% names(translation_all_novel_display(z, fn)))
  dd <- translation_all_novel_display(z, fn, reports = translation_reports_read(d))
  expect_identical(names(dd)[1:9], c('Gene', 'gene_id', 'Gene GO annotation', 'Report', 'Term', 'GO_ID', 'Ontology', 'Term family', 'Evidence tier'))
  expect_identical(translation_all_novel_display(z, fn, html = FALSE, reports = translation_reports_read(d))$Report,
                   c('likely (medium)', 'not yet reviewed', 'possible (low)'))
})

test_that('modal: all fields, bullets, escaped text, phone CSS', {
  d <- reports_fixture_dir(); on.exit(unlink(d, recursive = TRUE))
  r <- translation_reports_read(d)
  html <- as.character(translation_report_modal(r[1]))
  for (s in c('Conclusion', 'Key evidence', 'Simplest experiment', 'Expected result', 'Caveats', '/toy/evidence/UNK1',
              '2026-12-13T10:00:00Z', 'toy-agent/model', 'likely (medium)', 'agent review (individually judged)',
              'amino acid metabolic process (GO:0006520)', 'hypothesis generator', 'max-width:576px'))
    expect_match(html, s, fixed = TRUE, info = s)
  expect_identical(lengths(regmatches(html, gregexpr('<li>', html, fixed = TRUE))), 3L)
  expect_match(html, '&lt;b&gt;UNK1&lt;/b&gt;', fixed = TRUE)
  g <- as.character(translation_report_modal(r[2]))
  expect_match(g, 'all predicted terms of the gene', fixed = TRUE)
  expect_match(g, 'automated triage', fixed = TRUE)
  expect_match(as.character(translation_report_modal(r[4])), 'not in the newer release', fixed = TRUE)
})

test_that('unlocked data server: button click opens the modal; unknown or not_reviewed keys do nothing', {
  x <- fn_fixture_dir(); d <- reports_fixture_dir(); on.exit(unlink(c(x, d), recursive = TRUE))
  shown <- list()
  local_mocked_bindings(showModal = function(ui, ...) shown[[length(shown) + 1L]] <<- as.character(ui), .package = 'shiny')
  shiny::testServer(fn_data_module, args = list(browser_options = c(translation_data_dir = x, translation_reports_dir = d)), {
    session$setInputs(species = 'Homo sapiens', mode = 'functions', gene = fn_atf4, fn_view = 'all_novel')
    expect_no_error(output$all_novel)
    session$setInputs(report_open = 'ENSG00000999999|GO:0006520')
    expect_length(shown, 1L)
    expect_match(shown[[1]], 'Toy conclusion', fixed = TRUE)
    session$setInputs(report_open = 'ENSG00000128272|GO:0036499')   # not_reviewed
    session$setInputs(report_open = 'nope|*')
    session$setInputs(report_open = c('a', 'b'))
    expect_length(shown, 1L)
  })
})

test_that('a broken reports file warns and yields no reports', {
  d <- tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE))
  writeLines(c('a,b', '1,2'), file.path(d, 'reports_current.csv'))
  expect_warning(r <- translation_reports_read(d), 'lacks the report_key')
  expect_null(r)
})
