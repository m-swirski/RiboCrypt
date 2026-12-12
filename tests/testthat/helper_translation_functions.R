# Shared fixtures of the Translation function tests (moved from test_translation_functions.R).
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

fn_data_module <- function(id, browser_options) shiny::moduleServer(id, function(input, output, session) {
  srv <- translation_data_server(input, output, session, browser_options, gate = FALSE) })
