# Precomputed only (2026-12-12): the Contrasts tab shows stored contrast results and never fits live.

precomp_release <- function() {
  d <- tempfile('precomp'); dir.create(file.path(d, 'fit_cache'), recursive = TRUE)
  k1 <- strrep('a', 64); k2 <- strrep('b', 64); k3 <- strrep('c', 64)
  data.table::fwrite(data.frame(study = c('A', 'A', 'B'), context = c('__all__', 'HeLa', '__all__'),
                                reference = 'WT', comparison = 'infect', units = c(5L, 5L, 3L),
                                status = 'cached_descriptive', features = 10L, seconds = 1, cache_key = c(k1, k2, k3)),
                     file.path(d, 'descriptive_precompute_audit.csv'))
  saveRDS(list(table = data.frame(gene_id = 'g1'), descriptive = TRUE, source_key = k1), file.path(d, 'fit_cache', paste0(k1, '.rds')))
  saveRDS(list(table = data.frame(gene_id = 'g2'), descriptive = TRUE, source_key = k3), file.path(d, 'fit_cache', paste0(k3, '.rds')))
  d
}

precomp_dir <- function() {
  dir<-tempfile('qa6');dir.create(dir)
  ids<-paste0('g',1:6);ctx<-paste0('c',1:4)
  TE<-matrix(seq_len(24)/3,6,4,dimnames=list(ids,ctx))
  saveRDS(list(),file.path(dir,'atlas.rds')) # legacy marker for the species index
  saveRDS(list(version=1L,species='Homo sapiens',genes=6,contexts=4,source_experiments=character()),file.path(dir,'dataset.rds'))
  saveRDS(list(version=1L,species='Homo sapiens',TE=TE,RNA=TE,genes=data.frame(gene_id=ids,symbol=ids),source_experiments=character(),
    TE_definition='x',pooling='x',source_run='run'),file.path(dir,'atlas_core.rds'))
  units<-data.frame(biosample_id=paste0('b',1:13),
    condition=c('WT','WT','infect','infect','infect','WT','WT','WT','1-cell','cardio','cardio','cardio','cardio'),
    study=c(rep('A',5),rep('B',3),'P1',rep('P2',4)),context=c(rep('HeLa',5),rep('HEK',3),'embryo',rep('cm',4)),
    matched_R2=c(.5,.6,.7,.8,.9,.5,.5,.5,.9,.9,.9,.9,.9))
  saveRDS(list(units=units,definition='x'),file.path(dir,'pair_metadata.rds'))
  rm(list=ls(.translation_cache),envir=.translation_cache)
  dir
}

test_that('precomputed contrast helpers list only stored results and never fit', {
  d <- precomp_release(); on.exit(unlink(d, recursive = TRUE))
  a <- translation_precomputed_contrasts(d)
  expect_identical(a$study, c('A', 'B'))                    # k2 listed in the audit but its file is missing
  expect_identical(nrow(translation_precomputed_contrasts(d, 'A')), 1L)
  expect_identical(nrow(translation_precomputed_contrasts(d, 'A', 'HeLa')), 0L)
  expect_identical(nrow(translation_precomputed_contrasts(tempfile())), 0L)
  expect_identical(translation_precomputed_result(d, strrep('a', 64))$table$gene_id, 'g1')
  expect_null(translation_precomputed_result(d, strrep('d', 64)))
  expect_null(translation_precomputed_result(d, '../x'))
  html <- as.character(translation_precomputed_list_ui(a))
  expect_match(html, 'infect vs WT (all contexts; 5 profiles)', fixed = TRUE)
  expect_match(as.character(translation_precomputed_list_ui(a[0, ])), 'No precomputed contrast', fixed = TRUE)
  expect_match(translation_not_precomputed_text(), 'Not precomputed in this release', fixed = TRUE)
})

test_that('the server has no live model fit path and writes nothing into the release', {
  src <- paste(deparse(translation_data_server), collapse = '\n')
  for (p in c('ExtendedTask', 'future_promise', 'saveRDS', 'dir.create', 'fit_function', 'task$invoke'))
    expect_false(grepl(p, src, fixed = TRUE), info = p)
  expect_false(grepl('translation_fit(', src, fixed = TRUE))
  expect_match(as.character(translation_body_ui('te')), 'Show precomputed contrast', fixed = TRUE)
})

test_that('pressing the contrast button never calls a fit (custom-cohort and unstored contrasts)', {
  d <- precomp_release(); on.exit(unlink(d, recursive = TRUE))
  fits <- 0L
  local_mocked_bindings(translation_fit = function(...) { fits <<- fits + 1L; stop('LIVE FIT') })
  local_mocked_bindings(translation_precomputed_result = function(directory, key) NULL)
  dir <- precomp_dir(); on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  file.copy(file.path(d, c('descriptive_precompute_audit.csv', 'fit_cache')), dir, recursive = TRUE)
  shiny::testServer(translation_server, args = list(browser_options = c(translation_data_dir = dir), gate = FALSE), {
    session$flushReact()
    session$setInputs(species = 'Homo sapiens', mode = 'contrasts', pair_qc = TRUE, pair_r2_min = .188, include_unscored = FALSE,
                      all_units = TRUE, descriptive = TRUE, replication = FALSE, paired = FALSE, n_neighbours = 30)
    session$setInputs(study = 'A', cohort_context = '__all__', reference = 'WT', comparison = 'infect')
    expect_match(output$precomputed_list$html, 'infect vs WT', fixed = TRUE)
    session$setInputs(fit = 1)
    expect_false(grepl('LIVE FIT', output$fit_status$html, fixed = TRUE))
    expect_identical(fits, 0L)
  })
})

test_that('page frame: new labels, Gene is the default tab, questions kept as subtitles, Methods card', {
  html <- as.character(translation_body_ui('te'))
  for (l in c('Gene', 'Functions', 'Partners', 'Contrasts', 'Atlas')) expect_match(html, sprintf('data-value="%s"', tolower(l)), fixed = TRUE)
  expect_match(html, 'class="active">\\s*<a[^>]*data-value="gene"')
  pos <- vapply(c('gene', 'functions', 'partners', 'contrasts', 'atlas'), function(i) regexpr(sprintf('data-value="%s"', i), html, fixed = TRUE)[1], 1)
  expect_false(is.unsorted(pos))
  for (q in translation_tab_questions()) expect_match(html, q, fixed = TRUE)
  expect_identical(translation_mode_id('What changed?'), 'contrasts'); expect_identical(translation_mode_id('Atlas'), 'atlas')
  m <- as.character(translation_methods_card(list(go_snapshot = 'org.Hs.eg.db 3.22.0', build_key = 'k1')))
  expect_match(m, 'org.Hs.eg.db 3.22.0', fixed = TRUE); expect_match(m, 'Benjamini-Hochberg', fixed = TRUE)
  expect_false(grepl('denois', paste(html, m), ignore.case = TRUE))
})

test_that('contrast cache key engine ignores source references (load_all and installed give one key)', {
  e <- translation_fit_engine()
  expect_null(attr(e, 'srcref')); expect_null(attr(e, 'wholeSrcref'))
  f <- eval(parse(text = paste(deparse(translation_fit), collapse = '\n'), keep.source = TRUE))
  expect_identical(digest::digest(body(utils::removeSource(f)), algo = 'sha256'), digest::digest(e, algo = 'sha256'))
})
