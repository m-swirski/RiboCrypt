# Translation stores are explicit, versioned inputs; no implicit data discovery.
translation_option <- function(browser_options, key, default = '') {
  # Missing [[ keys throw for named character vectors, the standard app format.
  if (is.null(browser_options) || !key %in% names(browser_options)) return(default)
  value <- browser_options[[key]]
  if (length(value) != 1L || is.na(value) || !nzchar(value)) return(default)
  as.character(value)
}

translation_data_dir <- function(browser_options = NULL) {
  path.expand(translation_option(browser_options, 'translation_data_dir',
                                Sys.getenv('RIBOCRYPT_TRANSLATION_DIR', '')))
}

translation_read_bundle <- function(directory) {
  path <- file.path(directory, 'atlas.rds')
  if (!file.exists(path)) stop('Configure translation_data_dir with a prepared Translation dataset.', call. = FALSE)
  x <- readRDS(path)
  if (!identical(x$version, 1L)) stop('Unsupported Translation data version.')
  stopifnot(identical(rownames(x$TE), rownames(x$RNA)),
            identical(colnames(x$TE), colnames(x$RNA)), !anyDuplicated(x$genes$gene_id),
            identical(rownames(x$TE), x$genes$gene_id), all(is.finite(x$TE)), all(is.finite(x$RNA)))
  x
}

# Plain-language method text of the "Which genes move together?" view. The page always shows this
# app-side description: the TE definition string stored in a release (atlas_core.rds$TE_definition)
# is ignored, because older releases carry a person-named label in it.
translation_te_method_text <- function(definition = NULL) {
  paste0(
    'TE per gene and matched Ribo-seq/RNA-seq library pair: genes with at least 1 CPM in at least 70% of the ',
    'libraries of both assays are kept (replication-dependent histone genes excluded; all other genes are summed ',
    'into one "others" part); counts are converted to centred log-ratios (CLR) per library; per pair, the Ribo-seq ',
    'log-ratios are regressed on the RNA-seq log-ratios (least squares in isometric log-ratio coordinates) and the ',
    'residual, mapped back to CLR, is the TE (translation not explained by mRNA level). Gene set and gene order are ',
    'fixed for the release.')
}

translation_neighbour_method_text <- function() {
  paste0(
    'Neighbours: the TE profile of the selected gene over the selected contexts (at least three) is compared with ',
    'every other gene by the proportionality coefficient rho = 2 cov(x, y) / (var(x) + var(y)) of the per-gene ',
    'centred profiles (-1 to 1; 1 = identical profiles). Genes are ranked by |rho|: positive = coordinated, ',
    'negative = opposing. TE_rho is this score on TE profiles, RNA_rho the same score on the RNA (CLR) profiles; ',
    'genes with a flat profile over the selected contexts get no score.')
}

translation_method_reference <- function()
  'Based on: Liu et al. 2025, Nature Biotechnology, doi:10.1038/s41587-025-02718-5 (TE covariation across cell types).'

translation_neighbours <- function(bundle, gene_id, contexts = colnames(bundle$TE), n = 50L, precomputed = NULL) {
  if (!gene_id %in% rownames(bundle$TE)) stop('Gene is not in this atlas.')
  if (length(contexts) < 3L || anyDuplicated(contexts) || !all(contexts %in% colnames(bundle$TE)))
    stop('Select at least three distinct supported contexts for an exploratory neighbour query.')
  score <- function(x) {
    x <- x[, contexts, drop = FALSE]; z <- x - rowMeans(x); g <- match(gene_id, rownames(z))
    v <- rowSums(z^2); den <- v + v[g]
    r <- 2 * drop(z %*% z[g, ]) / den
    r[!is.finite(r) | v <= 1e-8 | v[g] <= 1e-8] <- NA_real_; r[g] <- NA_real_
    r
  }
  rna <- score(bundle$RNA)
  if (!is.null(precomputed) && identical(contexts,colnames(bundle$TE)) && n<=50L) {
    ix_pre<-which(precomputed$query==gene_id);z<-precomputed[ix_pre,];z<-z[order(abs(z$TE_rho),decreasing=TRUE),]
    z<-head(z,n);ix<-match(z$gene_id,bundle$genes$gene_id)
    if(anyNA(ix))stop('Precomputed neighbours and gene universe differ.')
    te<-rep(NA_real_,nrow(bundle$TE));te[ix]<-z$TE_rho
  } else {
    te <- score(bundle$TE);ix <- head(order(abs(te), decreasing = TRUE, na.last = NA), n)
  }
  data.table::data.table(gene_id=bundle$genes$gene_id[ix], symbol=bundle$genes$symbol[ix],
                        TE_rho=te[ix], RNA_rho=rna[ix], contexts=length(contexts),
                        direction=ifelse(te[ix] > 0, 'Coordinated', 'Opposing'))
}

# Convert Run membership into assay-library-level biological units. Complete
# technical sets are mandatory, and independent library preparations are not pooled.
translation_pair_store <- function(store, mapping) {
  mapping <- as.data.frame(mapping, stringsAsFactors=FALSE)
  if (!all(c('Run','biosample_id') %in% names(mapping))) stop('Mapping needs Run and biosample_id columns.')
  mapping$Run <- as.character(mapping$Run); mapping$biosample_id <- trimws(as.character(mapping$biosample_id))
  mapping$biosample_id[mapping$biosample_id %in% c('', 'NA', 'N/A')] <- NA_character_
  if (anyNA(mapping$Run) || any(!nzchar(mapping$Run)) || anyDuplicated(mapping$Run)) stop('Run identifiers must be nonempty and unique.')
  members <- store$run_members
  if (anyDuplicated(members$Run)) stop('Count store has ambiguous Run membership.')
  if (any(!mapping$Run %in% members$Run)) stop('Mapping contains Runs absent from the count store: ', paste(head(setdiff(mapping$Run,members$Run)),collapse=', '))
  members$biosample_id <- mapping$biosample_id[match(members$Run,mapping$Run)]
  libs <- unique(members$library_id); rows <- list()
  for (lib in libs) {
    m <- members[members$library_id == lib, , drop=FALSE]; ids <- unique(m$biosample_id[!is.na(m$biosample_id)])
    if (!length(ids)) next
    if (length(ids) != 1L || anyNA(m$biosample_id)) stop('Incomplete or conflicting technical Run mapping for ', lib)
    a <- unique(m$assay); if (length(a) != 1L || !a %in% c('RNA','RIBO')) stop('Invalid assay library.')
    rows[[length(rows)+1L]] <- data.frame(biosample_id=ids,assay=a,library_id=lib,technical_runs=nrow(m))
  }
  if (!length(rows)) stop('No mapped assay libraries.')
  inventory <- do.call(rbind,rows)
  if (anyDuplicated(paste(inventory$biosample_id,inventory$assay)))
    stop('Multiple independent assay libraries map to one biosample. Review library preparation/replicate identities before pooling.')
  units <- sort(intersect(inventory$biosample_id[inventory$assay=='RNA'],inventory$biosample_id[inventory$assay=='RIBO']))
  if (!length(units)) stop('No biosamples have both RNA and Ribo libraries.')
  select <- function(assay, counts) {
    r <- inventory[inventory$assay==assay,]; ids <- r$library_id[match(units,r$biosample_id)]
    if (!all(ids %in% colnames(counts))) stop('Mapped libraries lack count columns.')
    x <- counts[,ids,drop=FALSE];colnames(x)<-units;x
  }
  R <- select('RIBO',store$Ribo); A <- select('RNA',store$RNA)
  if (!identical(rownames(R),rownames(A))) stop('RNA/Ribo feature ordering differs.')
  md <- store$units
  # Imported IDs can differ from defaults: recover metadata through library identity.
  rlib <- inventory$library_id[match(paste(units,'RIBO'),paste(inventory$biosample_id,inventory$assay))]
  meta <- md[match(rlib,md$ribo_library_id),,drop=FALSE]
  meta$biosample_id <- units
  meta$rna_library_id <- inventory$library_id[match(paste(units,'RNA'),paste(inventory$biosample_id,inventory$assay))]
  for (col in intersect(c('condition','study','replicate','match_level'),names(mapping))) {
    vals <- vapply(units,function(id) {
      z <- unique(as.character(mapping[mapping$biosample_id %in% id,col])); z <- z[!is.na(z)&nzchar(z)]
      if (length(z)>1L) stop('Conflicting ',col,' for biosample ',id)
      if(length(z)) z else NA_character_
    },character(1))
    use <- !is.na(vals);meta[[col]][use]<-vals[use]
  }
  list(Ribo=R,RNA=A,units=meta,inventory=inventory,
       unmatched_biosamples=setdiff(unique(inventory$biosample_id),units),run_members=members,genes=store$genes,
       count_region=store$count_region,reference=store$reference)
}

#' Build Translation counts from Run-resolved ORFik collections
#' @param ribo_exp,rna_exp ORFik experiments preserving individual Runs.
#' @param run_map Reviewed table containing Run and biosample_id, and optionally
#'   condition, study, replicate and match_level.
#' @param ribo_counts,rna_counts Compatible unnormalized feature-by-Run matrices.
#'   Defaults import regional collection count tables. Supply compatible feature
#'   matrices if the collection annotations/count regions differ.
#' @return Validated paired count matrices and biological-unit metadata.
#' @export
ribocrypt_translation_pairs <- function(ribo_exp, rna_exp, run_map,
    ribo_counts=NULL, rna_counts=NULL) {
  extract <- function(df,counts,region) {
    runs <- as.character(df$Run)
    if (!length(runs) || anyNA(runs) || anyDuplicated(runs)) stop('Collection must preserve distinct Run identifiers.')
    if (is.null(counts)) {
      z <- ORFik::countTable(df,region,type='summarized')
      counts <- SummarizedExperiment::assay(z)
      cd <- as.data.frame(SummarizedExperiment::colData(z))
      if (!'Run' %in% names(cd)) stop('Collection count colData must retain Run; provide explicitly Run-keyed matrices otherwise.')
      if (anyDuplicated(cd$Run) || !all(runs %in% cd$Run)) stop('Collection count Run identities are incomplete or ambiguous.')
      counts <- counts[,match(runs,cd$Run),drop=FALSE];colnames(counts)<-runs
    }
    if (is.null(colnames(counts)) || !all(runs %in% colnames(counts))) stop('Counts must be keyed by Run.')
    counts[,runs,drop=FALSE]
  }
  if (!identical(BiocGenerics::organism(ribo_exp), BiocGenerics::organism(rna_exp))) stop('Collection species differ.')
  if (!identical(ORFik::findFa(ribo_exp),ORFik::findFa(rna_exp))) stop('Collection genome references differ.')
  if (methods::is(ribo_exp,'experiment') && methods::is(rna_exp,'experiment') && !identical(ribo_exp@txdb,rna_exp@txdb))stop('Collection transcript annotations differ.')
  R<-extract(ribo_exp,ribo_counts,'cds');A<-extract(rna_exp,rna_counts,'mrna')
  if (is.null(rownames(R)) || is.null(rownames(A)) || anyDuplicated(rownames(R)) || anyDuplicated(rownames(A))) stop('Provide unique compatible feature identities in both assays.')
  common<-intersect(rownames(R),rownames(A));if(!length(common))stop('Count regions have no compatible feature identities.')
  R<-R[match(common,rownames(R)),,drop=FALSE];A<-A[match(common,rownames(A)),,drop=FALSE]
  rm<-data.frame(Run=colnames(R),library_id=colnames(R),assay='RIBO')
  am<-data.frame(Run=colnames(A),library_id=colnames(A),assay='RNA')
  units<-data.frame(ribo_library_id=colnames(R),biosample_id=colnames(R),condition=as.character(ribo_exp$condition),study=ORFik::name(ribo_exp),replicate=as.character(ribo_exp$rep),match_level='user_review_required')
  store<-list(Ribo=R,RNA=A,run_members=rbind(rm,am),units=units,
              genes=data.frame(gene_id=rownames(R),symbol=rownames(R)),count_region='Ribo CDS / RNA mRNA',reference=ORFik::findFa(ribo_exp))
  # Collection Run columns are summed within a reviewed assay_library_id when
  # supplied; otherwise each Run is a distinct library (no assumed replication).
  if ('assay_library_id' %in% names(run_map)) {
    ids<-as.character(run_map$assay_library_id[match(store$run_members$Run,run_map$Run)])
    missing<-is.na(ids)|!nzchar(ids);ids[missing]<-store$run_members$library_id[missing]
    keys<-paste(store$run_members$assay,ids,sep='::');store$run_members$library_id<-keys
    collapse<-function(x,assay) {
      k<-keys[store$run_members$assay==assay];t(rowsum(t(x),group=k,reorder=FALSE))
    }
    store$Ribo<-collapse(R,'RIBO');store$RNA<-collapse(A,'RNA')
    old<-store$units;rkeys<-keys[seq_len(nrow(rm))]
    for (key in unique(rkeys)) {
      ix<-which(rkeys==key)
      if (length(unique(old$condition[ix]))>1L) stop('Technical library has conflicting conditions.')
    }
    store$units<-old[match(colnames(store$Ribo),rkeys),,drop=FALSE]
    store$units$ribo_library_id<-colnames(store$Ribo)
  }
  result<-translation_pair_store(store,run_map)
  result$species<-BiocGenerics::organism(ribo_exp)
  result
}

# Pair QC is distinct from biological correspondence and differential significance.
translation_pair_r2 <- function(pairs, qc = NULL) {
  R<-pairs$Ribo;A<-pairs$RNA
  if(!identical(dimnames(R),dimnames(A)))stop('Pair QC requires aligned features and units.')
  if(any(!is.finite(R))||any(!is.finite(A))||any(R<0)||any(A<0))stop('Invalid counts for pair QC.')
  frozen<-!is.null(qc)&&identical(pairs$reference,qc$reference)&&all(c(qc$feature_ids,qc$other_ids)%in%rownames(R))
  components<-function(x) {
    if(frozen)x<-rbind(x[qc$feature_ids,,drop=FALSE],others=colSums(x[qc$other_ids,,drop=FALSE]))
    z<-log(pmax(x,1));z-colMeans(z)[col(z)]
  }
  r<-components(R);a<-components(A)
  den<-sqrt(colSums(r*r)*colSums(a*a));rho<-colSums(r*a)/den
  rho[!is.finite(rho)]<-NA_real_
  list(R2=pmin(1,pmax(0,rho^2)),Pearson_r=rho,
       definition=if(frozen)qc$definition else 'Squared Pearson correlation across supplied common feature CLR-count components; zeros floored to one (reference cutoff is exploratory)')
}

translation_attach_pair_qc <- function(pairs, qc = NULL) {
  u<-pairs$units
  if(!is.null(qc)) {
    z<-qc$units[match(u$ribo_library_id,qc$units$ribo_library_id),,drop=FALSE]
    unchanged<-!is.na(z$qc_rna_library_id)&u$rna_library_id==z$qc_rna_library_id
    u$matched_R2<-ifelse(unchanged,z$matched_R2,NA_real_)
    u$matching_score<-ifelse(unchanged,z$matching_score,NA_real_)
    u$Ribo_CDS_fraction_proxy<-z$Ribo_CDS_fraction_proxy
  } else if(!'matched_R2'%in%names(u))u$matched_R2<-NA_real_
  missing<-!is.finite(u$matched_R2)
  if(any(missing)) {
    sub<-pairs;sub$Ribo<-pairs$Ribo[,missing,drop=FALSE];sub$RNA<-pairs$RNA[,missing,drop=FALSE]
    score<-translation_pair_r2(sub,qc);u$matched_R2[missing]<-score$R2
    pairs$pair_qc_definition<-score$definition
  } else pairs$pair_qc_definition<-qc$definition
  pairs$units<-u;pairs
}

translation_filter_pair_qc <- function(units, minimum = .188, enabled = TRUE, include_unscored = FALSE) {
  if(!isTRUE(enabled))return(units)
  if(length(minimum)!=1L||!is.finite(minimum)||minimum<0||minimum>1)stop('Pair R² cutoff must be between zero and one.')
  score<-if('matched_R2'%in%names(units))units$matched_R2 else rep(NA_real_,nrow(units))
  keep<-is.finite(score)&score>=minimum
  if(isTRUE(include_unscored))keep<-keep|!is.finite(score)
  units[keep,,drop=FALSE]
}

# ---- Function suggestions (schema v1 products: function_manifest.json, function_terms.fst,
# function_scores.fst, gene_summary.fst). Pure readers and filters; the app only filters stored rows.
# Called only from translation_data_server(), which starts after the 'translation' unlock.
translation_functions_files <- function()
  c(manifest = 'function_manifest.json', terms = 'function_terms.fst', scores = 'function_scores.fst',
    genes = 'gene_summary.fst')

.translation_functions_cache <- new.env(parent = emptyenv())

# NULL when the release has no function products (older releases keep the old view).
translation_functions_read <- function(dir) {
  if (is.null(dir) || length(dir) != 1L || is.na(dir) || !nzchar(dir) || !dir.exists(dir)) return(NULL)
  paths <- file.path(dir, translation_functions_files())
  if (!all(file.exists(paths))) return(NULL)
  dir <- normalizePath(dir); info <- file.info(paths)
  key <- paste(dir, paste(info$size, as.numeric(info$mtime), collapse = ','), sep = '|')
  if (exists(key, .translation_functions_cache, inherits = FALSE))
    return(get(key, .translation_functions_cache, inherits = FALSE))
  manifest <- jsonlite::fromJSON(paths[1], simplifyVector = TRUE)
  if (!identical(suppressWarnings(as.integer(manifest$schema_version)), 1L))
    stop('Unsupported Translation function schema version: ', format(manifest$schema_version), call. = FALSE)
  rd <- function(p, need) {
    z <- data.table::setDT(fst::read_fst(p))
    miss <- setdiff(need, names(z))
    if (length(miss)) stop(basename(p), ' lacks columns: ', paste(miss, collapse = ', '), call. = FALSE)
    z
  }
  terms <- rd(paths[2], c('GO_ID', 'GO_name', 'ontology', 'n_members', 'TE_AUROC', 'RNA_AUROC', 'term_cluster'))
  scores <- rd(paths[3], c('gene_id', 'symbol', 'GO_ID', 'novelty_class', 'evidence_tier', 'TE_percentile',
                           'RNA_percentile', 'TE_minus_RNA_percentile', 'TE_mean_abs_rho'))
  genes <- rd(paths[4], c('gene_id', 'symbol', 'n_GO_terms', 'go_unannotated'))
  if (anyDuplicated(terms$GO_ID) || anyDuplicated(genes$gene_id)) stop('Duplicated GO_ID or gene_id in function products.')
  x <- list(manifest = manifest, terms = terms, scores = scores, genes = genes, dir = dir, release = basename(dir))
  rm(list = ls(.translation_functions_cache), envir = .translation_functions_cache)  # one release per process
  assign(key, x, .translation_functions_cache)
  x
}

# Evidence tiers, best first (schema v1 order); known-member tiers come after the novel ones.
translation_function_tiers <- function() data.frame(
  tier = c('robust', 'te_specific', 'primary', 'exploratory', 'known_recovered', 'known_not_recovered'),
  label = c('Robust', 'TE-specific', 'Primary', 'Exploratory', 'Known, recovered', 'Known, not recovered'),
  definition = c(
    'TE-specific under the main TE definition and under three alternative TE definitions (pair-weighted, reversed gene order, plain log ratio).',
    'Primary, and the RNA percentile is at most 0.5 (RNA co-expression does not suggest the term).',
    'Top 1% of non-members by summed TE co-variation weight to the term members, and coherent (mean |rho| to the members exceeds the members\' own mean |rho| to each other).',
    'Top 5% of non-members by the same score, no coherence requirement.',
    'Annotated member; held out from the term and scored like a candidate, held-out percentile at least 0.99.',
    'Annotated member; held-out percentile below 0.99.'),
  stringsAsFactors = FALSE)

translation_function_tier_label <- function(tier) {
  t <- translation_function_tiers(); out <- t$label[match(tier, t$tier)]
  out[is.na(out)] <- as.character(tier[is.na(out)]); out
}

translation_function_status <- function(novelty_class, evidence_tier) {
  out <- c(novel_new = 'Novel', novel_refines_broader = 'Novel, refines a known broader term',
           novel_similar_term = 'Novel, similar term annotated', novel_unannotated_gene = 'Novel, GO-unannotated gene')[novelty_class]
  known <- novelty_class %in% 'known_member'
  out[known] <- ifelse(evidence_tier[known] %in% 'known_recovered', 'Known member, recovered', 'Known member, not recovered')
  out[is.na(out)] <- 'Unclassified'
  unname(out)
}

# Shared filter + ranking (tier, then q_random if present, then TE minus RNA percentile, then mean |rho|).
translation_functions_filter <- function(z, novel_only = TRUE, strict = FALSE, min_tier = 'primary') {
  tiers <- translation_function_tiers()$tier[1:4]
  if (!min_tier %in% tiers) stop('Unknown evidence tier: ', min_tier)
  novel_tiers <- tiers[seq_len(match(min_tier, tiers))]
  strict_classes <- c('novel_new', 'novel_unannotated_gene')
  is_known <- z$novelty_class == 'known_member'
  keep <- !is_known & z$evidence_tier %in% novel_tiers
  if (isTRUE(strict)) keep <- keep & z$novelty_class %in% strict_classes
  if (!isTRUE(novel_only)) keep <- keep | is_known
  z <- z[keep]
  translation_functions_rank(z)
}

translation_functions_rank <- function(z) {
  if (!nrow(z)) return(z)
  tr <- match(z$evidence_tier, translation_function_tiers()$tier)
  q <- if ('q_random' %in% names(z)) z$q_random else rep(NA_real_, nrow(z))
  z[order(tr, q, -z$TE_minus_RNA_percentile, -z$TE_mean_abs_rho, na.last = TRUE)]
}

# Near-duplicate terms (same term_cluster) collapse to the best-ranked row per gene; similar_terms counts the rest.
translation_functions_collapse <- function(z, terms) {
  if (!nrow(z)) return(cbind(z, similar_terms = integer()))
  z <- data.table::copy(z)
  cl <- terms$term_cluster[match(z$GO_ID, terms$GO_ID)]
  z[, cluster_key_ := ifelse(is.na(cl), paste0('t:', GO_ID), paste0('c:', cl))]
  z[, rank_ := seq_len(.N)]
  z[, similar_terms := .N - 1L, by = .(gene_id, cluster_key_)]
  z <- z[z[, .I[which.min(rank_)], by = .(gene_id, cluster_key_)]$V1]
  data.table::setorderv(z, 'rank_')
  z[, c('cluster_key_', 'rank_') := NULL]
  z
}

# Rows of moderately predictable terms (held-out TE AUROC 0.7-0.8) are hidden unless include_moderate = TRUE;
# gene_summary counts cover the predictable terms (TE AUROC > 0.8) only.
translation_functions_drop_moderate <- function(z, terms, include_moderate = FALSE) {
  if (isTRUE(include_moderate) || !nrow(z) || is.null(terms) || !'term_tier' %in% names(terms)) return(z)
  tt <- terms$term_tier[match(z$GO_ID, terms$GO_ID)]
  z[is.na(tt) | tt != 'moderate']
}

translation_gene_functions <- function(fn, gene_id, novel_only = TRUE, strict = FALSE, min_tier = 'primary', collapse = TRUE,
                                       include_moderate = FALSE) {
  want <- gene_id
  z <- translation_functions_drop_moderate(fn$scores[fn$scores$gene_id %in% want], fn$terms, include_moderate)
  z <- translation_functions_filter(z, novel_only, strict, min_tier)
  if (isTRUE(collapse)) z <- translation_functions_collapse(z, fn$terms)
  z
}

translation_term_candidates <- function(fn, GO_ID, novel_only = TRUE, strict = FALSE, min_tier = 'primary',
                                        unannotated_only = FALSE) {
  want <- GO_ID
  z <- translation_functions_filter(fn$scores[fn$scores$GO_ID %in% want], novel_only, strict, min_tier)
  if (isTRUE(unannotated_only)) z <- z[z$novelty_class == 'novel_unannotated_gene']
  z
}

# Known members of a term with the held-out percentile (member removed from the term and scored like a candidate).
translation_term_members <- function(fn, GO_ID) {
  want <- GO_ID
  z <- data.table::copy(fn$scores[fn$scores$GO_ID %in% want & fn$scores$novelty_class == 'known_member'])
  z[, held_out_percentile := TE_percentile]
  z[, recovered := evidence_tier == 'known_recovered']
  z[order(-held_out_percentile, na.last = TRUE)]
}

translation_term_members_summary <- function(m)
  sprintf('Known members (%d of %d recovered by held-out score)', sum(m$recovered, na.rm = TRUE), nrow(m))

# Display table (one row per gene x term); columns follow DESIGN 2.2 Card A.
translation_functions_display <- function(z, fn) {
  t <- fn$terms[match(z$GO_ID, fn$terms$GO_ID)]
  pct <- function(x) round(x, 4)
  out <- data.frame(Gene = ifelse(is.na(z$symbol) | !nzchar(z$symbol), z$gene_id, z$symbol), gene_id = z$gene_id,
    Term = t$GO_name, GO_ID = z$GO_ID, Ontology = t$ontology,
    Status = translation_function_status(z$novelty_class, z$evidence_tier),
    `Evidence tier` = translation_function_tier_label(z$evidence_tier), check.names = FALSE, stringsAsFactors = FALSE)
  if ('similar_terms' %in% names(z)) out$Term <- ifelse(z$similar_terms > 0, sprintf('%s (+%d similar)', out$Term, z$similar_terms), out$Term)
  if (all(c('partners_in_term', 'partners_expected') %in% names(z)))
    out$`Closest partners in term` <- ifelse(is.na(z$partners_in_term), NA_character_,
      sprintf('%d of 50 (%.1f expected)', as.integer(z$partners_in_term), z$partners_expected))
  out$`Mean |rho| to members` <- z$TE_mean_abs_rho
  if ('member_mean_abs_rho' %in% names(z)) out$`Members' own mean |rho|` <- z$member_mean_abs_rho
  out$`TE percentile` <- pct(z$TE_percentile); out$`RNA percentile` <- pct(z$RNA_percentile)
  if ('z_random' %in% names(z)) out$`z (random-set)` <- round(z$z_random, 2)
  if ('q_random' %in% names(z)) out$`q (random-set null)` <- signif(z$q_random, 3)
  out$`Term TE AUROC` <- t$TE_AUROC; out$`Term RNA AUROC` <- t$RNA_AUROC
  out
}

translation_term_members_display <- function(m) {
  data.frame(Gene = ifelse(is.na(m$symbol) | !nzchar(m$symbol), m$gene_id, m$symbol), gene_id = m$gene_id,
    Status = translation_function_status(m$novelty_class, m$evidence_tier),
    `Held-out TE percentile` = round(m$held_out_percentile, 4), `RNA percentile` = round(m$RNA_percentile, 4),
    check.names = FALSE, stringsAsFactors = FALSE)
}

translation_functions_empty_message <- function(min_tier = 'primary', novel_only = TRUE, strict = FALSE) {
  lab <- translation_function_tier_label(min_tier)
  what <- if (isTRUE(strict)) 'strict novel function' else if (isTRUE(novel_only)) 'novel function' else 'function'
  paste0('No ', what, ' passed the ', lab, ' tier. This is not evidence that the gene has no function.',
         if (isTRUE(novel_only)) ' Next: choose a lower evidence tier or untick Novel only to see known members.' else
           ' Next: choose a lower evidence tier.')
}

translation_functions_needs_release_note <- function()
  'Novel-only filter and evidence tiers need Translation release te_release_20261201_strand_fn1 or newer.'

# CSV of the visible table with a '#' header: release, GO snapshot, filters, tier definitions.
translation_functions_write_csv <- function(table, fn, filters, file) {
  t <- translation_function_tiers()
  snap <- if (is.null(fn$manifest$go_snapshot)) 'unknown' else as.character(fn$manifest$go_snapshot)
  hdr <- c(paste('# Translation function suggestions, release', fn$release),
           paste('# GO snapshot:', snap),
           paste0('# Filters: ', paste(names(filters), vapply(filters, function(v) paste(as.character(v), collapse = ','), character(1)), sep = '=', collapse = '; ')),
           '# Ranks are not probabilities: percentiles rank a gene among the non-members of a term.',
           paste0('# Tier ', t$label, ': ', t$definition))
  writeLines(hdr, file)
  data.table::fwrite(as.data.frame(table), file, append = TRUE, col.names = TRUE)
  invisible(file)
}

# ---- Functions sub-views (DESIGN 2.3, step 7): By term / All novel / Term benchmark. All read stored
# products only (function_scores, function_terms, gene_summary); nothing is computed from reads or fitted.
translation_functions_views <- function() c(term = 'By term', all_novel = 'All novel', benchmark = 'Term benchmark')

translation_novel_tiers <- function(min_tier = 'primary') {
  tiers <- translation_function_tiers()$tier[1:4]
  if (!min_tier %in% tiers) stop('Unknown evidence tier: ', min_tier)
  tiers[seq_len(match(min_tier, tiers))]
}

# Term family = the multiple-testing family of q_random: predictable (held-out TE AUROC > 0.8) or moderate (0.7-0.8).
translation_term_family <- function(fn, GO_ID) {
  if (!'term_tier' %in% names(fn$terms)) return(rep('Predictable', length(GO_ID)))
  tt <- fn$terms$term_tier[match(GO_ID, fn$terms$GO_ID)]
  out <- unname(c(predictable = 'Predictable', moderate = 'Moderate')[tt])
  out[is.na(out)] <- 'Unscored'
  out
}

# Novel predictions per scored term at min_tier and better (0 for scored terms without one).
translation_term_novel_counts <- function(fn, min_tier = 'primary') {
  want_tiers <- translation_novel_tiers(min_tier)
  s <- fn$scores
  scored <- unique(s$GO_ID)
  n <- s[s$novelty_class != 'known_member' & s$evidence_tier %in% want_tiers, .N, by = 'GO_ID']
  out <- data.table::data.table(GO_ID = scored, n_novel = n$N[match(scored, n$GO_ID)])
  out[is.na(n_novel), n_novel := 0L]
  out
}

# Term picker choices: scored terms sorted by the number of novel predictions (Primary and better), then name.
translation_term_choices <- function(fn, min_tier = 'primary') {
  n <- translation_term_novel_counts(fn, min_tier)
  t <- fn$terms[match(n$GO_ID, fn$terms$GO_ID)]
  nm <- ifelse(is.na(t$GO_name), n$GO_ID, t$GO_name)
  fam <- translation_term_family(fn, n$GO_ID)
  o <- order(-n$n_novel, fam == 'Moderate', nm)  # ties: predictable terms first
  lab <- sprintf('%s (%s) · %s novel%s', nm, n$GO_ID, format(n$n_novel, big.mark = ',', trim = TRUE),
                 ifelse(fam == 'Moderate', ' · moderate term', ''))
  stats::setNames(n$GO_ID[o], lab[o])
}

translation_gene_unannotated <- function(fn, z) {
  g <- fn$genes$go_unannotated[match(z$gene_id, fn$genes$gene_id)]
  (g %in% TRUE) | z$novelty_class == 'novel_unannotated_gene'
}

#' All novel predictions over all terms (both families), filtered server-side.
#' @param max_q NA (no q filter) or the largest q_random kept (ignored on releases without q_random)
#' @keywords internal
translation_all_novel <- function(fn, min_tier = 'primary', strict = FALSE, unannotated_only = FALSE,
                                  include_moderate = FALSE, max_q = NA_real_, collapse = TRUE) {
  z <- fn$scores[fn$scores$novelty_class != 'known_member' & fn$scores$evidence_tier %in% translation_novel_tiers(min_tier)]
  z <- translation_functions_drop_moderate(z, fn$terms, include_moderate)
  z <- translation_functions_filter(z, novel_only = TRUE, strict = strict, min_tier = min_tier)
  if (isTRUE(unannotated_only)) z <- z[translation_gene_unannotated(fn, z)]
  q <- suppressWarnings(as.numeric(max_q))
  if (length(q) == 1L && is.finite(q) && 'q_random' %in% names(z)) z <- z[!is.na(z$q_random) & z$q_random <= q]
  if (isTRUE(collapse)) z <- translation_functions_collapse(z, fn$terms)
  z
}

translation_all_novel_summary <- function(z, min_tier = 'primary') {
  sprintf('%s novel predictions: %s genes, %s terms (%s tier and better; %s of the genes have no GO annotation).',
          format(nrow(z), big.mark = ','), format(data.table::uniqueN(z$gene_id), big.mark = ','),
          format(data.table::uniqueN(z$GO_ID), big.mark = ','), translation_function_tier_label(min_tier),
          format(data.table::uniqueN(z$gene_id[z$novelty_class == 'novel_unannotated_gene']), big.mark = ','))
}

# Display of the All novel table: chip column for GO-unannotated genes (HTML when html = TRUE, text in CSV).
# reports: agent review table (translation_reports_read()); NULL = no Report column.
translation_all_novel_display <- function(z, fn, html = TRUE, reports = NULL, report_input = 'report_open') {
  d <- translation_functions_display(z, fn)
  un <- translation_gene_unannotated(fn, z)
  chip <- if (isTRUE(html)) ifelse(un, '<span class="label label-warning translation-unannotated-chip">GO-unannotated</span>', '') else
    ifelse(un, 'GO-unannotated', '')
  d$`Gene GO annotation` <- chip
  d$`Term family` <- translation_term_family(fn, z$GO_ID)
  if ('TE_score' %in% names(z)) d$`TE score` <- z$TE_score
  if (!is.null(reports)) d$Report <- translation_reports_column(z, reports, html = html, ns_input = report_input)
  first <- c('Gene', 'gene_id', 'Gene GO annotation', 'Term', 'GO_ID', 'Ontology', 'Term family', 'Evidence tier',
             intersect('Report', names(d)),
             intersect(c('z (random-set)', 'q (random-set null)', 'TE score'), names(d)), 'TE percentile', 'RNA percentile')
  d[, c(first, setdiff(names(d), first)), drop = FALSE]
}

# Term benchmark: held-out TE vs RNA AUROC of the scored terms with their novel counts.
translation_term_benchmark <- function(fn, min_tier = 'primary') {
  n <- translation_term_novel_counts(fn, min_tier)
  t <- fn$terms[fn$terms$GO_ID %in% n$GO_ID & !is.na(fn$terms$TE_AUROC) & !is.na(fn$terms$RNA_AUROC)]
  data.frame(GO_ID = t$GO_ID, GO_name = t$GO_name, n_members = t$n_members, TE_AUROC = t$TE_AUROC, RNA_AUROC = t$RNA_AUROC,
             family = translation_term_family(fn, t$GO_ID), n_novel = n$n_novel[match(t$GO_ID, n$GO_ID)], stringsAsFactors = FALSE)
}

# ---- Stable tab ids (DESIGN 2.1): the server compares ids, never labels. Old labels stay accepted as
# aliases (tests, scripts, saved states that sent the label as mode).
translation_tab_ids <- function() c(gene = 'Gene', functions = 'Functions',
  partners = 'Partners', contrasts = 'Contrasts', atlas = 'Atlas', about = 'About')
# Labels used before the page frame redesign (step 10); still accepted as mode values (old links, tests).
translation_tab_legacy_labels <- function() c(functions = 'What functions are suggested?',
  partners = 'Which genes move together?', contrasts = 'What changed?', atlas = 'Species overview')
# Question shown as a subtitle inside each tab, so the old labels stay recognisable.
translation_tab_questions <- function() c(gene = 'What is known and predicted for one gene?',
  functions = 'What functions are suggested?', partners = 'Which genes move together?',
  contrasts = 'What changed between two conditions?', atlas = 'What data is the atlas built from?',
  about = 'How was this analysis made?')

translation_mode_id <- function(x) {
  if (is.null(x) || length(x) != 1L || is.na(x)) return('')
  x <- as.character(x); ids <- translation_tab_ids()
  if (x %in% names(ids)) return(x)
  hit <- match(x, ids)
  if (!is.na(hit)) return(names(ids)[hit])
  legacy <- translation_tab_legacy_labels(); hit <- match(x, legacy)
  if (!is.na(hit)) return(names(legacy)[hit])
  x
}

# ---- Gene tab (DESIGN 2.2). Pure helpers: lookups in stored products and rho of one gene against a few
# rows of the stored TE / RNA matrices (atlas_core); no model fit.
translation_gene_rho <- function(M, gene_id, ids) {
  ids <- ids[ids %in% rownames(M) & ids != gene_id]
  if (!gene_id %in% rownames(M) || !length(ids)) return(stats::setNames(numeric(), character()))
  x <- M[c(gene_id, ids), , drop = FALSE]; z <- x - rowMeans(x)
  v <- rowSums(z^2); r <- 2 * drop(z[-1, , drop = FALSE] %*% z[1, ]) / (v[-1] + v[1])
  r[!is.finite(r) | v[-1] <= 1e-8 | v[1] <= 1e-8] <- NA_real_
  stats::setNames(r, ids)
}

# Members of a term with the strongest signed TE rho to the gene (all atlas contexts).
translation_gene_term_detail <- function(bundle, fn, gene_id, GO_ID, n = 20L) {
  m <- translation_term_members(fn, GO_ID)
  want <- gene_id; m <- m[m$gene_id != want]
  te <- translation_gene_rho(bundle$TE, gene_id, m$gene_id); rna <- translation_gene_rho(bundle$RNA, gene_id, m$gene_id)
  out <- data.frame(Member = ifelse(is.na(m$symbol) | !nzchar(m$symbol), m$gene_id, m$symbol), gene_id = m$gene_id,
    TE_rho = unname(te[m$gene_id]), RNA_rho = unname(rna[m$gene_id]),
    `Held-out TE percentile` = round(m$held_out_percentile, 4), check.names = FALSE, stringsAsFactors = FALSE)
  out <- out[order(-abs(out$TE_rho), na.last = TRUE), , drop = FALSE]
  rownames(out) <- NULL
  utils::head(out, n)
}

# Top coordinated and opposing partners over all atlas contexts (existing neighbour score).
translation_gene_partners <- function(bundle, gene_id, n_pos = 10L, n_neg = 5L) {
  z <- translation_neighbours(bundle, gene_id, colnames(bundle$TE), n = nrow(bundle$TE))
  z <- z[is.finite(z$TE_rho)]
  pos <- z[z$TE_rho > 0]; pos <- utils::head(pos[order(-pos$TE_rho)], n_pos)
  neg <- z[z$TE_rho < 0]; neg <- utils::head(neg[order(neg$TE_rho)], n_neg)
  out <- rbind(pos, neg)
  data.frame(Partner = ifelse(is.na(out$symbol) | !nzchar(out$symbol), out$gene_id, out$symbol), gene_id = out$gene_id,
             Direction = out$direction, TE_rho = out$TE_rho, RNA_rho = out$RNA_rho, stringsAsFactors = FALSE)
}

# TE and RNA of one gene per context, centred per gene, sorted by TE (highest first).
translation_gene_contexts <- function(bundle, gene_id) {
  te <- bundle$TE[gene_id, ]; rna <- bundle$RNA[gene_id, colnames(bundle$TE)]
  z <- data.frame(context = colnames(bundle$TE), TE = unname(te - mean(te)), RNA = unname(rna - mean(rna)),
                  stringsAsFactors = FALSE)
  z <- z[order(-z$TE), , drop = FALSE]; rownames(z) <- NULL
  z
}

translation_gene_contexts_text <- function(z, k = 3L) {
  k <- min(k, nrow(z)); f <- function(i) paste0(z$context[i], ' (', sprintf('%+.2f', z$TE[i]), ')', collapse = ', ')
  paste0('Highest TE: ', f(seq_len(k)), '. Lowest TE: ', f(rev(utils::tail(seq_len(nrow(z)), k))), '.')
}

translation_gene_badge <- function(row) {
  if (is.null(row) || !nrow(row)) return('')
  if (isTRUE(row$go_unannotated)) 'GO-unannotated gene' else sprintf('%d known GO terms', as.integer(row$n_GO_terms))
}

# Tile values from gene_summary; the novel count follows the selected tier (stored count when one exists for
# that tier, else the number of collapsed rows of the gene at that tier).
translation_gene_tiles <- function(fn, gene_id, min_tier = 'primary', strict = FALSE, include_moderate = FALSE) {
  want <- gene_id; g <- fn$genes[fn$genes$gene_id %in% want]
  if (!nrow(g)) return(NULL)
  col <- if (isTRUE(include_moderate)) '' else if (isTRUE(strict)) (if (min_tier == 'primary') 'n_novel_strict' else '') else paste0('n_novel_', min_tier)
  novel <- if (col %in% names(g)) as.integer(g[[col]]) else
    nrow(translation_gene_functions(fn, gene_id, TRUE, strict, min_tier, include_moderate = include_moderate))
  num <- function(x, d = 2) if (is.null(x) || is.na(x)) 'NA' else formatC(x, format = 'f', digits = d)
  list(novel = novel, tier = translation_function_tier_label(min_tier),
       known = sprintf('%d of %d', as.integer(g$n_known_recovered), as.integer(g$n_scored_member_terms)),
       te_sd = num(g$TE_sd), te_sd_percentile = num(100 * g$TE_sd_percentile, 0), te_rna_ratio = num(g$TE_RNA_sd_ratio),
       partner = if (is.na(g$top_partner)) 'none' else g$top_partner, partner_rho = num(g$top_partner_rho),
       badge = translation_gene_badge(g), transcript_id = if ('transcript_id' %in% names(g)) g$transcript_id else NA_character_)
}

translation_gene_outside_atlas_message <- function(gene_id, n_genes)
  sprintf('%s is not in the %s-gene atlas: expression or variance filter.', gene_id, format(n_genes, big.mark = ','))

translation_gene_needs_release_note <- function()
  'Gene overview needs Translation release te_release_20261201_strand_fn1 or newer. Co-moving partners are shown below.'

# ---- Statistics products (release fn2+): tier calibration (P5) and per-gene contrasts (P4). Read only from
# translation_data_server() (after the unlock); NULL when the release does not have them.
translation_tier_calibration <- function(dir) {
  f <- file.path(dir %||% '', 'tier_calibration.csv')
  if (length(f) != 1L || !file.exists(f)) return(NULL)
  as.data.frame(data.table::fread(f, integer64 = 'double'))
}

translation_tier_calibration_text <- function(cal, tier) {
  if (is.null(cal) || !nrow(cal) || !tier %in% cal$tier) return(NULL)
  r <- cal[cal$tier == tier, , drop = FALSE][1, ]
  if (is.na(r$hit_rate)) return('Not calibrated: this tier was not computed for the older annotation snapshot.')
  sprintf('Of %s predictions of this kind made with older GO labels, %s (%.2f%%) were annotated later; random gene-term pairs: %.3f%% (%.0f-fold).',
          format(r$n_predictions_old_labels, big.mark = ','), format(r$n_later_annotated, big.mark = ','), 100 * r$hit_rate,
          100 * r$baseline_rate, r$fold_over_baseline)
}

translation_gene_contrast_files <- function() c(rows = 'gene_contrasts.fst', index = 'gene_contrasts_index.fst')

# Largest |deltaTE| precomputed contrasts of one gene (ranged fst read through the index).
translation_gene_contrasts <- function(dir, gene_id, n = 10L) {
  if (is.null(dir) || length(gene_id) != 1L || is.na(gene_id)) return(NULL)
  p <- file.path(dir, translation_gene_contrast_files())
  if (!all(file.exists(p))) return(NULL)
  idx <- fst::read_fst(p[2])  # data.frame: no data.table scoping of gene_id
  hit <- idx[idx$gene_id == gene_id, , drop = FALSE]
  if (!nrow(hit)) return(data.frame())
  z <- fst::read_fst(p[1], from = hit$from[1], to = hit$to[1])
  stopifnot(all(z$gene_id == gene_id))
  z <- z[order(-abs(z$deltaTE)), , drop = FALSE]; rownames(z) <- NULL
  utils::head(z, n)
}

translation_gene_contrasts_display <- function(z) {
  ctx <- ifelse(z$context == '__all__', 'all contexts', z$context)
  data.frame(Study = z$study, Context = ctx, Comparison = paste(z$comparison, 'vs', z$reference),
    `n per arm` = paste0(z$n_comparison, ' / ', z$n_reference), `RNA log2FC` = signif(z$RNA_log2FC, 3),
    `Ribo log2FC` = signif(z$Ribo_log2FC, 3), deltaTE = signif(z$deltaTE, 3),
    `Rank in contrast` = z$deltaTE_rank_in_contrast, check.names = FALSE, stringsAsFactors = FALSE)
}
