# Regenerate the schema v1 function-product fixture (SCHEMA_v1.md): Rscript make_fixture.R (run in this directory).
# Toy values, not real results; an ATF4-like gene has known and novel rows.
library(data.table)
terms <- data.table(
  GO_ID = c('GO:0034976', 'GO:0036499', 'GO:0070059', 'GO:0006520', 'GO:1901605', 'GO:0005634'),
  GO_name = c('response to endoplasmic reticulum stress', 'PERK-mediated unfolded protein response',
              'intrinsic apoptotic signaling pathway in response to endoplasmic reticulum stress',
              'amino acid metabolic process', 'alpha-amino acid metabolic process', 'nucleus'),
  ontology = c('BP', 'BP', 'BP', 'BP', 'BP', 'CC'), n_members = c(250L, 20L, 40L, 300L, 200L, 900L),
  TE_AUROC = c(.85, .83, .81, .88, .87, .6), RNA_AUROC = c(.8, .7, .75, .82, .8, .62),
  random_TE_AUROC = .5, random_RNA_AUROC = .5)
terms[, TE_minus_RNA := TE_AUROC - RNA_AUROC]
terms[, term_tier := ifelse(TE_AUROC > .8, 'predictable', 'not_scored')]
terms[, term_cluster := c(1L, 2L, 3L, 4L, 4L, NA_integer_)]
terms[, cluster_representative := c(TRUE, TRUE, TRUE, TRUE, FALSE, NA)]
terms[, `:=`(n_known_recovered = 1L, n_novel_robust = 0L, n_novel_te_specific = 0L, n_novel_primary = 1L,
             n_novel_unannotated_genes = 0L)]
s <- function(gene_id, symbol, GO_ID, cls, tier, te, rna, rho)
  data.table(gene_id, symbol, GO_ID, novelty_class = cls, evidence_tier = tier, TE_score = te / 10, TE_percentile = te,
             TE_rank = ifelse(cls == 'known_member', NA_integer_, as.integer(round((1 - te) * 10000)) + 1L),
             RNA_percentile = rna, RNA_rank = ifelse(cls == 'known_member', NA_integer_, 100L),
             TE_minus_RNA_percentile = te - rna, TE_mean_abs_rho = rho, RNA_mean_abs_rho = rho / 2,
             member_mean_abs_rho = .3)
scores <- rbind(
  s('ENSG00000128272', 'ATF4', 'GO:0034976', 'known_member', 'known_recovered', .995, .9, .5),
  s('ENSG00000128272', 'ATF4', 'GO:0036499', 'novel_refines_broader', 'te_specific', .996, .4, .45),
  s('ENSG00000128272', 'ATF4', 'GO:0070059', 'novel_similar_term', 'exploratory', .96, .7, .2),
  s('ENSG00000128272', 'ATF4', 'GO:0006520', 'novel_new', 'primary', .993, .8, .4),
  s('ENSG00000128272', 'ATF4', 'GO:1901605', 'novel_new', 'primary', .992, .8, .35),
  s('ENSG00000070669', 'ASNS', 'GO:0006520', 'known_member', 'known_recovered', .999, .99, .6),
  s('ENSG00000135069', 'PSAT1', 'GO:0006520', 'known_member', 'known_not_recovered', .9, .95, .3),
  s('ENSG00000999999', 'UNK1', 'GO:0006520', 'novel_unannotated_gene', 'robust', .998, .3, .5),
  s('ENSG00000175197', 'DDIT3', 'GO:0036499', 'known_member', 'known_recovered', .997, .9, .55))
scores[, coherence_pass := evidence_tier %in% c('robust', 'te_specific', 'primary')]
scores[, top_1_percent := TE_percentile >= .99 & novelty_class != 'known_member']
scores[, TE_specific := RNA_percentile <= .5]
scores[, all_models_pass := ifelse(evidence_tier == 'robust', TRUE, NA)]
scores[, partners_in_term := c(7L, 3L, 0L, 2L, 2L, 9L, 1L, 5L, 4L)]
scores[, partners_expected := 50 * terms$n_members[match(GO_ID, terms$GO_ID)] / 10494]
genes <- data.table(gene_id = c('ENSG00000128272', 'ENSG00000070669', 'ENSG00000135069', 'ENSG00000999999', 'ENSG00000175197'),
  symbol = c('ATF4', 'ASNS', 'PSAT1', 'UNK1', 'DDIT3'), n_GO_terms = c(120L, 40L, 30L, 0L, 80L),
  go_unannotated = c(FALSE, FALSE, FALSE, TRUE, FALSE), n_scored_member_terms = c(1L, 1L, 1L, 0L, 1L),
  n_known_recovered = c(1L, 1L, 0L, 0L, 1L), n_novel_robust = c(0L, 0L, 0L, 1L, 0L),
  n_novel_te_specific = c(1L, 0L, 0L, 1L, 0L), n_novel_primary = c(2L, 0L, 0L, 1L, 0L),
  n_novel_strict = c(1L, 0L, 0L, 1L, 0L), top_novel_GO_ID = c('GO:0036499', NA, NA, 'GO:0006520', NA),
  top_novel_tier = c('te_specific', NA, NA, 'robust', NA), TE_sd = c(.8, .5, .4, .6, .7),
  TE_sd_percentile = c(.95, .6, .5, .7, .9), RNA_sd = c(.6, .5, .5, .5, .6), TE_RNA_sd_ratio = c(1.33, 1, .8, 1.2, 1.17),
  top_partner = c('DDIT3', 'PSAT1', 'ASNS', 'ATF4', 'ATF4'), top_partner_rho = c(.8, .7, .7, .6, .8))
fst::write_fst(terms, 'function_terms.fst'); fst::write_fst(scores, 'function_scores.fst'); fst::write_fst(genes, 'gene_summary.fst')
jsonlite::write_json(list(schema_version = 1L, go_snapshot = 'org.Hs.eg.db 3.20.0 (fixture)', build_utc = '2026-12-12T00:00:00Z',
  source_run = 'fixture', build_code = list(), files = c('function_terms.fst', 'function_scores.fst', 'gene_summary.fst'),
  tiers_present = c('robust', 'te_specific', 'primary', 'exploratory'), statistics_present = FALSE),
  'function_manifest.json', auto_unbox = TRUE, pretty = TRUE)
