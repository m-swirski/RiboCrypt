# Pure helpers for building the Translation "functions" products
# (function_terms.fst, function_scores.fst, gene_summary.fst).
# Used by inst/scripts/prepare_translation_functions.R; the app never calls these.
# Definitions: translation redesign DESIGN sections 3-4, SCHEMA_v1.

#' Evidence tier order (best first)
#' @noRd
tfb_tier_levels <- function() {
  c("robust", "te_specific", "primary", "exploratory",
    "known_recovered", "known_not_recovered")
}

#' Term tier from the held-out term AUROC
#' predictable: > 0.8, moderate: 0.7-0.8, not_scored otherwise.
#' @noRd
tfb_term_tier <- function(TE_AUROC, predictable = 0.8, moderate = 0.7) {
  out <- rep("not_scored", length(TE_AUROC))
  out[!is.na(TE_AUROC) & TE_AUROC >= moderate] <- "moderate"
  out[!is.na(TE_AUROC) & TE_AUROC > predictable] <- "predictable"
  out
}

#' Evidence tier of gene x term rows
#' Non-members: robust = te_specific + all_models_pass; te_specific = primary +
#' RNA_percentile <= 0.5; primary = top_1_percent + coherence_pass;
#' exploratory = TE_percentile >= 0.95 otherwise (NA when below).
#' Members: held-out TE_percentile >= 0.99 -> known_recovered.
#' @noRd
tfb_evidence_tier <- function(is_member, TE_percentile, top_1_percent,
                              coherence_pass, RNA_percentile, all_models_pass,
                              recovered = 0.99, exploratory = 0.95,
                              rna_max = 0.5) {
  n <- length(is_member)
  stopifnot(length(TE_percentile) == n, length(top_1_percent) == n,
            length(coherence_pass) == n, length(RNA_percentile) == n,
            length(all_models_pass) == n)
  is_true <- function(x) !is.na(x) & x
  primary <- !is_member & is_true(top_1_percent) & is_true(coherence_pass)
  te_spec <- primary & !is.na(RNA_percentile) & RNA_percentile <= rna_max
  robust <- te_spec & is_true(all_models_pass)
  out <- rep(NA_character_, n)
  out[!is_member & !is.na(TE_percentile) & TE_percentile >= exploratory] <- "exploratory"
  out[primary] <- "primary"
  out[te_spec] <- "te_specific"
  out[robust] <- "robust"
  out[is_member] <- ifelse(is_true(TE_percentile[is_member] >= recovered),
                           "known_recovered", "known_not_recovered")
  out
}

#' Exact held-out percentile of each member (plain R reference implementation)
#' The member is removed from the seed set and scored as
#' (sum of weights to the other members) / degree, then ranked among all
#' non-members scored against the same reduced seed set (ties count half).
#' Equal to the fold AUROC of the leave-one-out term benchmark.
#' @noRd
tfb_heldout_percentile <- function(weights, seeds, degree = rowSums(weights)) {
  stopifnot(length(seeds) >= 2L, !anyDuplicated(seeds))
  degree <- pmax(degree, .Machine$double.eps)
  negatives <- setdiff(seq_len(nrow(weights)), seeds)
  total <- rowSums(weights[, seeds, drop = FALSE])
  vapply(seeds, function(j) {
    pos <- (total[j] - weights[j, j]) / degree[j]
    neg <- (total[negatives] - weights[negatives, j]) / degree[negatives]
    (sum(neg < pos) + 0.5 * sum(neg == pos)) / length(neg)
  }, numeric(1))
}

#' Pairwise member overlap between target terms and all terms
#' @return data.table target, other, overlap, n_target, n_other, jaccard
#' @noRd
tfb_term_overlap <- function(memberships, targets) {
  mem <- unique(data.table::data.table(gene_id = memberships$gene_id,
                                       GO_ID = memberships$GO_ID))
  size <- mem[, .(n = .N), by = GO_ID]
  tg <- mem[GO_ID %in% targets, .(gene_id, target = GO_ID)]
  ov <- merge(tg, mem[, .(gene_id, other = GO_ID)], by = "gene_id",
              allow.cartesian = TRUE)[, .(overlap = .N), by = .(target, other)]
  ov[size, n_target := i.n, on = c(target = "GO_ID")]
  ov[size, n_other := i.n, on = c(other = "GO_ID")]
  ov[, jaccard := overlap / (n_target + n_other - overlap)]
  ov[]
}

#' Novelty class of gene x term pairs (DESIGN 3.1), from member sets only
#' known_member: gene annotated to the term. novel_unannotated_gene: gene has
#' no annotation at all. novel_refines_broader: gene annotated to another term
#' holding >= `containment` of this term's members. novel_similar_term: gene
#' annotated to another term with member Jaccard >= `jaccard`. Else novel_new.
#' @param pairs data.frame with gene_id, GO_ID
#' @param memberships data.frame gene_id, GO_ID: the term universe used for
#'  membership, containment and similarity
#' @param annotated_genes genes with any annotation (any term, any size)
#' @noRd
tfb_novelty_class <- function(pairs, memberships, annotated_genes,
                              containment = 0.95, jaccard = 0.5) {
  P <- data.table::data.table(row = seq_len(nrow(pairs)), gene_id = pairs$gene_id,
                              GO_ID = pairs$GO_ID)
  mem <- unique(data.table::data.table(gene_id = memberships$gene_id,
                                       GO_ID = memberships$GO_ID))
  ov <- tfb_term_overlap(mem, unique(P$GO_ID))
  jac_min <- jaccard
  share_min <- containment
  rel <- ov[other != target & overlap >= share_min * n_target]
  # Pair x (other term the gene is annotated to) x relation to the target term
  hit <- merge(P, mem[, .(gene_id, other = GO_ID)], by = "gene_id",
               allow.cartesian = TRUE)
  hit <- merge(hit, rel[, .(target, other)],
               by.x = c("GO_ID", "other"), by.y = c("target", "other"))
  sim <- merge(P, mem[, .(gene_id, other = GO_ID)], by = "gene_id",
               allow.cartesian = TRUE)
  sim <- merge(sim, ov[other != target & jaccard >= jac_min, .(target, other)],
               by.x = c("GO_ID", "other"), by.y = c("target", "other"))
  is_member <- P[mem, on = c("gene_id", "GO_ID"), nomatch = NULL, which = TRUE]
  cls <- rep("novel_new", nrow(P))
  cls[unique(sim$row)] <- "novel_similar_term"
  cls[unique(hit$row)] <- "novel_refines_broader"
  cls[!(P$gene_id %in% annotated_genes)] <- "novel_unannotated_gene"
  cls[is_member] <- "known_member"
  cls
}

#' Members of the term among the gene's strongest partners
#' @param pairs data.frame gene_id, GO_ID
#' @param neighbours data.frame query, gene_id (top partners per query gene)
#' @param memberships data.frame gene_id, GO_ID
#' @param n_universe number of genes in the atlas (expected = n_top * n_members / (n_universe - 1))
#' @noRd
tfb_partners_in_term <- function(pairs, neighbours, memberships, n_universe,
                                 n_top = 50L) {
  nb <- split(neighbours$gene_id, neighbours$query)
  mem <- split(memberships$gene_id, memberships$GO_ID)
  n_members <- lengths(mem)
  observed <- mapply(function(g, t) {
    p <- nb[[g]]
    if (is.null(p)) return(0L)
    sum(p %in% setdiff(mem[[t]], g))
  }, pairs$gene_id, pairs$GO_ID, USE.NAMES = FALSE)
  list(partners_in_term = as.integer(observed),
       partners_expected = unname(n_top * as.numeric(n_members[pairs$GO_ID]) /
                                    (n_universe - 1)))
}

#' Cluster terms by member Jaccard (average linkage, cut at 1 - jaccard)
#' @return data.table GO_ID, term_cluster, cluster_representative (largest AUROC)
#' @noRd
tfb_term_clusters <- function(memberships, terms, auroc, jaccard = 0.5) {
  mem <- data.table::data.table(gene_id = memberships$gene_id, GO_ID = memberships$GO_ID)
  mem <- unique(mem[GO_ID %in% terms])
  ov <- tfb_term_overlap(mem, terms)
  J <- matrix(0, length(terms), length(terms), dimnames = list(terms, terms))
  J[cbind(match(ov$target, terms), match(ov$other, terms))] <- ov$jaccard
  if (length(terms) == 1L) {
    cl <- 1L
  } else {
    h <- stats::hclust(stats::as.dist(1 - J), method = "average")
    cl <- stats::cutree(h, h = 1 - jaccard + 1e-12)
  }
  cl <- as.integer(factor(cl, levels = unique(cl)))
  dt <- data.table::data.table(GO_ID = terms, term_cluster = cl, auroc = auroc)
  dt[, cluster_representative := seq_len(.N) == which.max(auroc), by = term_cluster]
  dt[, auroc := NULL]
  dt[]
}

#' Order rows best first: tier, TE minus RNA percentile, mean abs rho to members
#' @noRd
tfb_row_order <- function(evidence_tier, TE_minus_RNA_percentile, TE_mean_abs_rho) {
  order(match(evidence_tier, tfb_tier_levels()), -TE_minus_RNA_percentile,
        -TE_mean_abs_rho, na.last = TRUE)
}
