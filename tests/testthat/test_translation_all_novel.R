# Functions sub-views (DESIGN 2.3, step 7): All novel table, term picker sorted by novel predictions,
# GO-unannotated chip, Term benchmark click. Fixtures: helper_translation_functions.R.

fn_fixture <- function() {
  d <- fn_fixture_dir()
  list(dir = d, fn = translation_functions_read(d))
}

test_that('All novel: every novel row of every term, tiers, strict, unannotated, collapse', {
  x <- fn_fixture(); on.exit(unlink(x$dir, recursive = TRUE)); fn <- x$fn
  z <- translation_all_novel(fn)
  expect_false(any(z$novelty_class == 'known_member'))
  expect_identical(z$gene_id, c('ENSG00000999999', fn_atf4, fn_atf4))       # robust, te_specific, primary (collapsed)
  expect_identical(z$evidence_tier, c('robust', 'te_specific', 'primary'))
  expect_identical(z$similar_terms[3], 1L)                                  # GO:0006520 + GO:1901605 share a cluster
  expect_identical(nrow(translation_all_novel(fn, collapse = FALSE)), 4L)
  expect_identical(translation_all_novel(fn, min_tier = 'robust')$gene_id, 'ENSG00000999999')
  expect_identical(nrow(translation_all_novel(fn, min_tier = 'exploratory')), 4L)
  expect_identical(translation_all_novel(fn, unannotated_only = TRUE)$gene_id, 'ENSG00000999999')
  expect_setequal(translation_all_novel(fn, strict = TRUE)$novelty_class, c('novel_unannotated_gene', 'novel_new'))
  expect_match(translation_all_novel_summary(z), '^3 novel predictions: 2 genes, 2 terms \\(Primary tier and better; 1 of the genes')
  # q filter uses q_random when the release has it; absent column: no filter
  expect_identical(nrow(translation_all_novel(fn, max_q = 0.05)), 3L)
  fq <- fn; fq$scores <- data.table::copy(fn$scores)
  fq$scores[, q_random := ifelse(gene_id == 'ENSG00000999999', 0.001, 0.2)]
  expect_identical(translation_all_novel(fq, max_q = 0.05)$gene_id, 'ENSG00000999999')
})

test_that('All novel display: chip column for GO-unannotated genes, family, text chip in CSV', {
  x <- fn_fixture(); on.exit(unlink(x$dir, recursive = TRUE)); fn <- x$fn
  z <- translation_all_novel(fn)
  d <- translation_all_novel_display(z, fn)
  expect_identical(names(d)[1:8], c('Gene', 'gene_id', 'Gene GO annotation', 'Term', 'GO_ID', 'Ontology', 'Term family', 'Evidence tier'))
  expect_match(d$`Gene GO annotation`[1], 'translation-unannotated-chip', fixed = TRUE)
  expect_identical(d$`Gene GO annotation`[2:3], c('', ''))
  expect_identical(unique(d$`Term family`), 'Predictable')
  expect_identical(translation_all_novel_display(z, fn, html = FALSE)$`Gene GO annotation`, c('GO-unannotated', '', ''))
  expect_identical(translation_term_family(list(terms = data.table::data.table(GO_ID = 'a', term_tier = 'moderate')), c('a', 'b')),
                   c('Moderate', 'Unscored'))
})

test_that('term picker lists scored terms sorted by novel predictions', {
  x <- fn_fixture(); on.exit(unlink(x$dir, recursive = TRUE)); fn <- x$fn
  ch <- translation_term_choices(fn)
  expect_setequal(unname(ch), c('GO:0034976', 'GO:0036499', 'GO:0070059', 'GO:0006520', 'GO:1901605'))  # unscored GO:0005634 left out
  expect_identical(unname(ch[1]), 'GO:0006520')
  expect_match(names(ch)[1], 'amino acid metabolic process (GO:0006520) · 2 novel', fixed = TRUE)
  expect_setequal(unname(ch[4:5]), c('GO:0034976', 'GO:0070059'))
  b <- translation_term_benchmark(fn)
  expect_identical(b$n_novel[match('GO:0006520', b$GO_ID)], 2L)
})

test_that('Functions sub-views in the page: All novel table, row click opens the Gene tab, CSV, benchmark click', {
  x <- fn_fixture(); on.exit(unlink(x$dir, recursive = TRUE)); d <- x$dir
  shiny::testServer(fn_data_module, args = list(browser_options = c(translation_data_dir = d)), {
    session$setInputs(species = 'Homo sapiens', mode = 'functions', gene = fn_atf4)
    expect_identical(srv$fn_view(), 'term')
    expect_identical(unname(srv$term_choices()[1:2]), c('', 'GO:0006520'))
    expect_error(srv$all_novel())                                   # hidden sub-view does no work
    session$setInputs(fn_view = 'all_novel')
    expect_identical(nrow(srv$all_novel()), 3L)
    expect_match(output$all_novel_summary$html, '3 novel predictions', fixed = TRUE)
    expect_no_error(output$all_novel)                               # server-side paged DT widget
    session$setInputs(an_preset_unannotated = 1)
    session$setInputs(an_unannotated = TRUE)
    expect_identical(srv$all_novel()$gene_id, 'ENSG00000999999')
    session$setInputs(an_unannotated = FALSE, an_tier = 'robust')
    expect_identical(nrow(srv$all_novel()), 1L)
    session$setInputs(an_tier = 'primary', an_collapse = FALSE)
    expect_identical(nrow(srv$all_novel()), 4L)
    csv <- readLines(output$all_novel_download)
    expect_match(csv[1], '# Translation function suggestions, release', fixed = TRUE)
    expect_true(any(grepl('view=all_novel', csv, fixed = TRUE)))
    expect_true(any(grepl('GO-unannotated', csv, fixed = TRUE)))
    expect_false(any(grepl('<span', csv, fixed = TRUE)))
    session$setInputs(all_novel_rows_selected = 1L)                 # robust row: UNK1
    session$setInputs(fn_view = 'benchmark', benchmark_term = 'GO:0036499')
    session$setInputs(fn_view = 'term', pathway = 'GO:0036499')
    expect_identical(srv$candidates()$gene_id, fn_atf4)
    session$setInputs(pathway = 'GO:0006520', fn_unannotated = TRUE)
    expect_identical(srv$candidates()$gene_id, 'ENSG00000999999')
  })
})

test_that('All novel row click and benchmark click send the gene / term with its option (server selectize)', {
  x <- fn_fixture(); on.exit(unlink(x$dir, recursive = TRUE)); d <- x$dir
  sent <- list()
  local_mocked_bindings(updateSelectizeInput = function(session, inputId, label = NULL, choices = NULL, selected = NULL, ...) {
    sent[[length(sent) + 1L]] <<- list(id = inputId, choices = choices, selected = selected); invisible() }, .package = 'shiny')
  tabs <- character()
  local_mocked_bindings(updateTabsetPanel = function(session, inputId, selected = NULL) { tabs <<- c(tabs, selected); invisible() }, .package = 'shiny')
  shiny::testServer(fn_data_module, args = list(browser_options = c(translation_data_dir = d)), {
    session$setInputs(species = 'Homo sapiens', mode = 'functions', gene = fn_atf4, fn_view = 'all_novel')
    session$setInputs(all_novel_rows_selected = 1L)
    g <- Filter(function(s) identical(s$id, 'gene') && identical(s$selected, 'ENSG00000999999'), sent)
    expect_length(g, 1L)
    expect_true('ENSG00000999999' %in% g[[1]]$choices)
    expect_identical(tail(tabs, 1), 'gene')
    session$setInputs(benchmark_term = 'GO:0036499')
    p <- Filter(function(s) identical(s$id, 'pathway') && identical(s$selected, 'GO:0036499'), sent)
    expect_length(p, 1L)
    session$setInputs(benchmark_term = 'GO:not-a-term')             # unknown ids are ignored
    expect_length(Filter(function(s) identical(s$selected, 'GO:not-a-term'), sent), 0L)
  })
})

test_that('All novel UI text names the algorithm, never a person or lab', {
  html <- paste(as.character(translation_all_novel_ui(shiny::NS('t'))), translation_functions_views(), collapse = ' ')
  expect_match(html, 'GO-unannotated genes only', fixed = TRUE)
  expect_false(grepl('Cenik|Smith', html))
})
