# Function suggestions (schema v1 products): readers, novel/tier filters, Functions tab (DESIGN steps 5-6).
fn_fixture_dir <- function(with_functions = TRUE) {
  dir <- tempfile('trfn'); dir.create(dir)
  src <- testthat::test_path('fixtures', 'translation_functions')
  if (with_functions) file.copy(file.path(src, RiboCrypt:::translation_functions_files()), dir)
  ids <- c('ENSG00000128272', 'ENSG00000070669', 'ENSG00000135069', 'ENSG00000999999', 'ENSG00000175197')
  sym <- c('ATF4', 'ASNS', 'PSAT1', 'UNK1', 'DDIT3')
  # non-degenerate profiles: ASNS coordinated with ATF4, PSAT1 opposing (Gene tab partners and member rho)
  TE <- rbind(c(1, 2, 3, 4), c(1.1, 2.2, 2.9, 4.1), c(4, 3, 2.2, 1), c(1, 3, 2, 4), c(2, 1, 4, 3))
  dimnames(TE) <- list(ids, paste0('c', 1:4))
  saveRDS(list(), file.path(dir, 'atlas.rds'))
  saveRDS(list(version = 1L, species = 'Homo sapiens', genes = 5, contexts = 4, source_experiments = character()), file.path(dir, 'dataset.rds'))
  saveRDS(list(version = 1L, species = 'Homo sapiens', TE = TE, RNA = TE[, 4:1], genes = data.frame(gene_id = ids, symbol = sym),
               source_experiments = character(), TE_definition = 'Smith-style ILR regression', pooling = 'x', source_run = 'run'),
          file.path(dir, 'atlas_core.rds'))
  saveRDS(list(terms = data.frame(GO_ID = 'GO:0006520', GO_name = 'amino acid metabolic process', TE_AUROC = .88, RNA_AUROC = .82, n_genes = 300L),
               candidates = data.frame(gene_id = 'ENSG00000999999', symbol = 'UNK1', GO_ID = 'GO:0006520', GO_name = 'amino acid metabolic process', TE_rank = 3L),
               retained = data.frame(gene_id = character(), symbol = character(), GO_ID = character(), GO_name = character(), TE_rank = integer()),
               memberships = data.frame(gene_id = c('ENSG00000070669', 'ENSG00000135069'), GO_ID = 'GO:0006520')),
          file.path(dir, 'atlas_go.rds'))
  rm(list = ls(.translation_cache), envir = .translation_cache)
  dir
}
fn_atf4 <- 'ENSG00000128272'

test_that('reader: NULL on an old release, schema check, cached per directory', {
  old <- fn_fixture_dir(FALSE); on.exit(unlink(old, recursive = TRUE), add = TRUE)
  expect_null(translation_functions_read(old)); expect_null(translation_functions_read('')); expect_null(translation_functions_read(NULL))
  d <- fn_fixture_dir(); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  fn <- translation_functions_read(d)
  expect_identical(fn$manifest$schema_version, 1L); expect_true(data.table::is.data.table(fn$scores))
  expect_identical(nrow(fn$scores), 9L); expect_identical(fn$release, basename(d))
  expect_true(identical(translation_functions_read(d), fn))
  m <- jsonlite::fromJSON(file.path(d, 'function_manifest.json')); m$schema_version <- 2L
  jsonlite::write_json(m, file.path(d, 'function_manifest.json'), auto_unbox = TRUE)
  expect_error(translation_functions_read(d), 'schema version')
})

test_that('gene view: novel only never returns a member; tiers, strict and collapse', {
  d <- fn_fixture_dir(); on.exit(unlink(d, recursive = TRUE)); fn <- translation_functions_read(d)
  z <- translation_gene_functions(fn, fn_atf4)            # novel, primary and better, collapsed
  expect_false(any(z$novelty_class == 'known_member'))
  expect_identical(z$GO_ID, c('GO:0036499', 'GO:0006520'))  # te_specific before primary; GO:1901605 collapsed
  expect_identical(z$similar_terms, c(0L, 1L))
  expect_identical(nrow(translation_gene_functions(fn, fn_atf4, collapse = FALSE)), 3L)
  expect_identical(translation_gene_functions(fn, fn_atf4, strict = TRUE)$GO_ID, 'GO:0006520')
  expect_identical(nrow(translation_gene_functions(fn, fn_atf4, min_tier = 'exploratory', collapse = FALSE)), 4L)
  expect_identical(nrow(translation_gene_functions(fn, fn_atf4, min_tier = 'robust')), 0L)
  all <- translation_gene_functions(fn, fn_atf4, novel_only = FALSE, collapse = FALSE)
  expect_true('known_member' %in% all$novelty_class); expect_identical(nrow(all), 4L)
  expect_error(translation_gene_functions(fn, fn_atf4, min_tier = 'known_recovered'), 'Unknown evidence tier')
  expect_false('similar_terms' %in% names(fn$scores))      # no in-place modification of the cached table
  disp <- translation_functions_display(z, fn)
  expect_identical(disp$Status, c('Novel, refines a known broader term', 'Novel'))
  expect_identical(disp$`Evidence tier`, c('TE-specific', 'Primary'))
  expect_match(disp$Term[2], '(+1 similar)', fixed = TRUE)
  expect_match(disp$`Closest partners in term`[1], '^3 of 50 \\(')
})

test_that('term view: candidates ranked by tier, unannotated chip, members with held-out percentile', {
  d <- fn_fixture_dir(); on.exit(unlink(d, recursive = TRUE)); fn <- translation_functions_read(d)
  z <- translation_term_candidates(fn, 'GO:0006520')
  expect_identical(z$symbol, c('UNK1', 'ATF4'))
  expect_identical(translation_term_candidates(fn, 'GO:0006520', unannotated_only = TRUE)$symbol, 'UNK1')
  expect_identical(sum(translation_term_candidates(fn, 'GO:0006520', novel_only = FALSE)$novelty_class == 'known_member'), 2L)
  m <- translation_term_members(fn, 'GO:0006520')
  expect_identical(m$symbol, c('ASNS', 'PSAT1')); expect_identical(m$recovered, c(TRUE, FALSE))
  expect_identical(m$held_out_percentile, c(.999, .9))
  expect_identical(translation_term_members_summary(m), 'Known members (1 of 2 recovered by held-out score)')
  expect_identical(translation_function_status(c('novel_unannotated_gene', 'novel_similar_term', 'known_member', 'known_member'),
                                               c('robust', 'exploratory', 'known_recovered', 'known_not_recovered')),
                   c('Novel, GO-unannotated gene', 'Novel, similar term annotated', 'Known member, recovered', 'Known member, not recovered'))
})

test_that('ranking: tier, then q_random, then TE minus RNA percentile, then mean |rho|', {
  z <- data.table::data.table(evidence_tier = c('primary', 'primary', 'robust', 'primary'), q_random = c(.2, .1, .5, .1),
                              TE_minus_RNA_percentile = c(.9, .1, 0, .1), TE_mean_abs_rho = c(0, .1, 0, .5))
  expect_identical(translation_functions_rank(z)$TE_mean_abs_rho, c(0, .5, .1, 0))
  z[, q_random := NULL]
  expect_identical(translation_functions_rank(z)$TE_minus_RNA_percentile, c(0, .9, .1, .1))
})

test_that('empty state, CSV header and tier text describe the algorithm', {
  expect_match(translation_functions_empty_message('primary'), 'No novel function passed the Primary tier. This is not evidence that the gene has no function', fixed = TRUE)
  expect_match(translation_functions_empty_message('robust', strict = TRUE), 'No strict novel function passed the Robust tier', fixed = TRUE)
  d <- fn_fixture_dir(); on.exit(unlink(d, recursive = TRUE)); fn <- translation_functions_read(d)
  f <- tempfile(fileext = '.csv')
  translation_functions_write_csv(translation_functions_display(translation_gene_functions(fn, fn_atf4), fn), fn,
                                  list(novel_only = TRUE, strict = FALSE, min_tier = 'primary'), f)
  l <- readLines(f)
  expect_match(l[1], basename(d), fixed = TRUE); expect_match(l[2], 'org.Hs.eg.db', fixed = TRUE)
  expect_match(l[3], 'novel_only=TRUE; strict=FALSE; min_tier=primary', fixed = TRUE)
  expect_true(any(grepl('^# Tier Robust: ', l)))
  body <- data.table::fread(f, skip = sum(startsWith(l, '#')))
  expect_identical(nrow(body), 2L)
})

test_that('method text always comes from the app, never from the stored TE definition', {
  for (def in c('Smith-style ILR regression', 'custom definition by Jane Doe', NA, NULL))
    expect_false(grepl('Smith|Jane|Doe', translation_te_method_text(def)))
  expect_identical(translation_te_method_text('Smith-style ILR regression'), translation_te_method_text())
})

fn_data_module <- function(id, browser_options) shiny::moduleServer(id, function(input, output, session) {
  srv <- translation_data_server(input, output, session, browser_options, gate = FALSE) })

test_that('Functions tab: term view hides members by default, Novel only off adds them, members collapsed', {
  d <- fn_fixture_dir(); on.exit(unlink(d, recursive = TRUE))
  shiny::testServer(fn_data_module, args = list(browser_options = c(translation_data_dir = d)), {
    session$setInputs(species = 'Homo sapiens', mode = 'What functions are suggested?', gene = fn_atf4, pathway = 'GO:0006520')
    expect_false(any(srv$candidates()$novelty_class == 'known_member'))
    expect_identical(srv$candidates_table()$Gene, c('UNK1', 'ATF4'))
    expect_false(any(grepl('Known GO member', unlist(srv$candidates_table()))))
    expect_match(output$functions_controls$html, 'Novel only', fixed = TRUE)
    expect_match(output$members_frame$html, 'Known members (1 of 2 recovered by held-out score)', fixed = TRUE)
    expect_match(output$members_frame$html, '<details', fixed = TRUE)
    session$setInputs(fn_novel_only = FALSE)
    expect_identical(sum(srv$candidates()$novelty_class == 'known_member'), 2L)
    session$setInputs(fn_novel_only = TRUE, fn_tier = 'robust')
    expect_identical(srv$candidates_table()$Gene, 'UNK1')
    session$setInputs(pathway = '', fn_tier = 'robust')     # gene view, nothing at the robust tier
    expect_error(output$candidates, 'No novel function passed the Robust tier')
    session$setInputs(fn_tier = 'primary')
    expect_identical(srv$candidates()$GO_ID, c('GO:0036499', 'GO:0006520'))
    expect_match(paste(readLines(output$functions_download), collapse = '\n'), '# GO snapshot: org.Hs.eg.db', fixed = TRUE)
    session$setInputs(mode = 'Which genes move together?', contexts = paste0('c', 1:4))
    expect_match(output$atlas_note$html, 'centred log-ratios', fixed = TRUE)
    expect_false(grepl('Smith', output$atlas_note$html, fixed = TRUE))   # stored person-named label never shown
  })
})

test_that('Functions tab on an old release: old view and the needs-release note', {
  d <- fn_fixture_dir(FALSE); on.exit(unlink(d, recursive = TRUE))
  shiny::testServer(fn_data_module, args = list(browser_options = c(translation_data_dir = d)), {
    session$setInputs(species = 'Homo sapiens', mode = 'What functions are suggested?', gene = fn_atf4, pathway = 'GO:0006520', broad = TRUE)
    expect_null(srv$functions())
    expect_match(output$functions_controls$html, 'need Translation release te_release_20261201_strand_fn1 or newer', fixed = TRUE)
    expect_identical(srv$candidates_table()$symbol, 'UNK1')
    expect_false(grepl('<details', output$members_frame$html, fixed = TRUE))
    expect_error(srv$term_members())
  })
})

test_that('a locked session reads none of the function products', {
  d <- fn_fixture_dir(); on.exit(unlink(d, recursive = TRUE))
  reads <- 0L
  local_mocked_bindings(translation_functions_read = function(dir) { reads <<- reads + 1L; stop('read') },
                        translation_cached_read = function(path) stop('read'))
  withr::local_options(RiboCrypt.experimental_unlock = NULL, RiboCrypt.experimental_unlock_file = NULL)
  v <- experimental_unlock_setup('test-unlock-value')
  shiny::testServer(function(input, output, session) {
    experimental_session_init(session, v, now = function() 1e6)
    translation_server('translation', c(translation_data_dir = d))
  }, {
    session$flushReact()
    session$setInputs(`translation-species` = 'Homo sapiens', `translation-mode` = 'What functions are suggested?',
                      `translation-gene` = fn_atf4, `translation-fn_novel_only` = FALSE)
    session$flushReact()
    for (o in c('functions_controls', 'members_frame', 'candidates')) expect_error(output[[paste0('translation-', o)]], info = o)
    expect_identical(reads, 0L)
  })
  assign('wrong', numeric(), envir = .rc_experimental_env)
})

# ---- Stable tab ids (DESIGN step 1) and Gene tab (steps 8-9)
test_that('tab ids: labels are aliases, the server compares ids only', {
  expect_identical(translation_mode_id('What functions are suggested?'), 'functions')
  expect_identical(translation_mode_id('Species overview'), 'atlas')
  expect_identical(translation_mode_id('gene'), 'gene'); expect_identical(translation_mode_id(NULL), '')
  ids <- names(translation_tab_ids())
  expect_identical(ids, c('gene', 'functions', 'partners', 'contrasts', 'atlas'))
  html <- as.character(translation_body_ui('te'))
  for (id in ids) expect_match(html, sprintf('data-value="%s"', id), fixed = TRUE)
  src <- paste(deparse(translation_data_server), collapse = '\n')
  for (l in translation_tab_ids()) expect_false(grepl(paste0("=='", l, "'"), src, fixed = TRUE), info = l)
  # a relabelled tab still drives the same logic: the server only sees the id
  d <- fn_fixture_dir(); on.exit(unlink(d, recursive = TRUE))
  local_mocked_bindings(translation_tab_ids = function() c(gene = 'G', functions = 'Renamed functions', partners = 'P',
                                                          contrasts = 'C', atlas = 'A'))
  shiny::testServer(fn_data_module, args = list(browser_options = c(translation_data_dir = d)), {
    session$setInputs(species = 'Homo sapiens', mode = 'functions', gene = fn_atf4, pathway = '')
    expect_identical(srv$mode(), 'functions'); expect_identical(srv$candidates()$GO_ID, c('GO:0036499', 'GO:0006520'))
    session$setInputs(mode = 'Renamed functions'); expect_identical(srv$mode(), 'functions')
  })
})

test_that('pure Gene tab helpers: tiles, member rho, partners, contexts', {
  d <- fn_fixture_dir(); on.exit(unlink(d, recursive = TRUE)); fn <- translation_functions_read(d)
  b <- readRDS(file.path(d, 'atlas_core.rds'))
  x <- translation_gene_tiles(fn, fn_atf4)
  g <- fn$genes[fn$genes$gene_id == fn_atf4]
  expect_identical(x$novel, g$n_novel_primary); expect_identical(x$known, '1 of 1')
  expect_identical(x$partner, g$top_partner); expect_identical(x$badge, '120 known GO terms')
  expect_identical(translation_gene_tiles(fn, fn_atf4, 'te_specific')$novel, g$n_novel_te_specific)
  expect_identical(translation_gene_tiles(fn, fn_atf4, strict = TRUE)$novel, g$n_novel_strict)
  expect_identical(translation_gene_tiles(fn, fn_atf4, 'exploratory')$novel, 3L)   # no stored column: collapsed rows
  expect_identical(translation_gene_tiles(fn, 'ENSG00000999999')$badge, 'GO-unannotated gene')
  expect_null(translation_gene_tiles(fn, 'ENSG_NOT'))
  det <- translation_gene_term_detail(b, fn, fn_atf4, 'GO:0006520')
  expect_identical(det$Member, c('PSAT1', 'ASNS'))          # sorted by |TE rho|
  z <- b$TE[c(fn_atf4, 'ENSG00000135069'), ]; z <- z - rowMeans(z)
  expect_equal(det$TE_rho[1], 2 * sum(z[1, ] * z[2, ]) / (sum(z[1, ]^2) + sum(z[2, ]^2)))
  expect_lt(det$TE_rho[1], 0); expect_gt(det$TE_rho[2], 0.9)
  p <- translation_gene_partners(b, fn_atf4, 2L, 1L)
  expect_identical(p$Partner, c('ASNS', 'UNK1', 'PSAT1')); expect_identical(p$Direction, c('Coordinated', 'Coordinated', 'Opposing'))
  cx <- translation_gene_contexts(b, fn_atf4)
  expect_identical(cx$context, paste0('c', 4:1)); expect_equal(sum(cx$TE), 0)
  expect_identical(translation_gene_contexts_text(cx, 1L), 'Highest TE: c4 (+1.50). Lowest TE: c1 (-1.50).')
})

test_that('Gene tab: tiles equal gene_summary, row click gives the member detail, partners and contexts', {
  d <- fn_fixture_dir(); on.exit(unlink(d, recursive = TRUE))
  shiny::testServer(fn_data_module, args = list(browser_options = c(translation_data_dir = d)), {
    session$setInputs(species = 'Homo sapiens', mode = 'gene', gene = fn_atf4)
    g <- srv$functions()$genes[gene_id == fn_atf4]
    html <- output$gene_view$html
    expect_match(html, 'Predicted functions', fixed = TRUE); expect_match(html, 'Co-moving partners', fixed = TRUE)
    tiles <- output$gene_tiles$html
    for (v in c(g$n_novel_primary, sprintf('%d of %d', g$n_known_recovered, g$n_scored_member_terms),
                formatC(g$TE_sd, format = 'f', digits = 2), g$top_partner, formatC(g$top_partner_rho, format = 'f', digits = 2),
                formatC(g$TE_RNA_sd_ratio, format = 'f', digits = 2)))
      expect_match(tiles, as.character(v), fixed = TRUE)
    expect_match(output$gene_header$html, '120 known GO terms', fixed = TRUE)
    expect_identical(srv$gene_fn_rows()$GO_ID, c('GO:0036499', 'GO:0006520'))
    expect_false(any(srv$gene_fn_rows()$novelty_class == 'known_member'))
    expect_error(srv$gene_detail())                       # nothing selected yet
    session$setInputs(gene_functions_rows_selected = 2L)
    expect_identical(srv$gene_detail()$GO_ID, 'GO:0006520')
    expect_identical(srv$gene_detail()$rows$Member, c('PSAT1', 'ASNS'))
    expect_match(output$gene_term_detail_frame$html, 'amino acid metabolic process', fixed = TRUE)
    expect_identical(srv$gene_partners()$Partner[1], 'ASNS')
    expect_match(output$gene_contexts_text$html, 'Highest TE: c4', fixed = TRUE)
    session$setInputs(gene_fn_tier = 'robust')
    expect_error(output$gene_functions, 'No novel function passed the Robust tier. This is not evidence that the gene has no function')
    session$setInputs(gene = 'ENSG_NOT')
    expect_match(output$gene_view$html, 'ENSG_NOT is not in the 5-gene atlas: expression or variance filter', fixed = TRUE)
    expect_error(srv$gene_partners())
  })
})

test_that('Gene tab on an old release: needs-release note plus partners only', {
  d <- fn_fixture_dir(FALSE); on.exit(unlink(d, recursive = TRUE))
  shiny::testServer(fn_data_module, args = list(browser_options = c(translation_data_dir = d)), {
    session$setInputs(species = 'Homo sapiens', mode = 'gene', gene = fn_atf4)
    html <- output$gene_view$html
    expect_match(html, 'Gene overview needs Translation release te_release_20261201_strand_fn1 or newer', fixed = TRUE)
    expect_match(html, 'Co-moving partners', fixed = TRUE); expect_false(grepl('Predicted functions', html, fixed = TRUE))
    expect_identical(nrow(srv$gene_partners()), 4L)
    expect_error(srv$gene_tiles()); expect_error(srv$gene_fn_rows())
  })
})
