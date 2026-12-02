# Study-aware statistics of the MegaBrowser (phase 3, builder M; statistics review proposal 1).
# Libraries of one study share cells, protocol and batch, so they are not independent observations:
# the independent unit is the study (BioProject). Everything here tests or summarises across studies.

#' Enrichment of a metadata term in a cluster, with the study as the unit
#'
#' Unit: one study x term (the libraries of that term in that study). Value of a unit for cluster k:
#' the share of its libraries that fall in cluster k (each study counts once, however many libraries
#' it has). Effect size of term T in cluster k: mean share over the studies of T minus the mean share
#' over the study x term units of all other terms, in percentage points. Test: two-sided Wilcoxon
#' rank-sum test of the units of T against the other units (normal approximation with tie and
#' continuity correction, as `wilcox.test(exact = FALSE)`), only when the term has at least
#' `min_studies` studies and so do the other terms; Benjamini-Hochberg over all tested cells.
#' A cell is "supported" when the term has at least `min_studies` studies and, for a positive
#' effect, at least `min_studies` studies have libraries in the cell.
#' Limits: a study with several terms contributes one unit per term (units of one study are not
#' fully independent); terms confounded with protocol across studies stay confounded.
#' Without study ids the effect is the pooled library share difference, with no P value.
#' @param term character, metadata term per library
#' @param cluster cluster / group per library (factor levels give the column order)
#' @param study character, study per library, or NULL
#' @param min_studies integer, default 3
#' @return data.table, one row per term x cluster: Term, Cluster, Libraries, Libraries_term, Studies,
#' Studies_term, Largest_study_pct, Share_term_pct, Share_other_pct, Difference_pp, P, BH, Supported
#' @keywords internal
megabrowser_study_enrichment <- function(term, cluster, study = NULL, min_studies = 3L) {
  term <- as.character(term)
  cl_levels <- if (is.factor(cluster)) levels(droplevels(cluster)) else as.character(sort(unique(cluster)))
  cluster <- factor(as.character(cluster), levels = cl_levels)
  terms <- sort(unique(term))
  term_f <- factor(term, levels = terms)
  n_cell <- unclass(table(term_f, cluster))
  n_term <- rowSums(n_cell); n_cluster <- colSums(n_cell); n <- sum(n_cell)
  out <- data.table::data.table(Term = rep(terms, length(cl_levels)), Cluster = rep(cl_levels, each = length(terms)),
                                Libraries = as.vector(n_cell), Libraries_term = rep(unname(n_term), length(cl_levels)))
  has_study <- !is.null(study) && length(study) == length(term) && any(!is.na(study))
  if (!has_study) {
    other <- n - n_term
    share_term <- n_cell / n_term
    share_other <- sweep(-n_cell, 2L, n_cluster, "+") / ifelse(other > 0, other, NA_real_)
    out[, `:=`(Studies = NA_integer_, Studies_term = NA_integer_, Largest_study_pct = NA_real_,
               Share_term_pct = 100 * as.vector(share_term), Share_other_pct = 100 * as.vector(share_other))]
    out[, `:=`(Difference_pp = Share_term_pct - Share_other_pct, P = NA_real_, BH = NA_real_, Supported = FALSE)]
    return(out[])
  }
  study <- as.character(study); study[is.na(study)] <- "(unknown study)"
  unit <- paste(study, term, sep = "\r")
  units <- unique(unit)
  unit_term <- factor(term[match(units, unit)], levels = terms)
  counts <- unclass(table(factor(unit, levels = units), cluster))        # units x clusters, libraries
  share <- counts / rowSums(counts)
  n_units <- tabulate(unit_term, nbins = length(terms))                   # studies per term
  total <- length(units)
  # Rows by term via match(), not x[terms, ]: a blank term ("") is a valid group but can never be
  # selected by name (subscript out of bounds in Factor enrichment, UI test 2026-12-02).
  by_term <- function(x) { s <- rowsum(x, unit_term, reorder = TRUE); s[match(terms, rownames(s)), , drop = FALSE] }
  sum_term <- by_term(share)
  mean_term <- sum_term / n_units
  mean_other <- sweep(-sum_term, 2L, colSums(share), "+") / ifelse(total - n_units > 0, total - n_units, NA_real_)
  # Wilcoxon rank-sum of each term's units against all other units, per cluster (vectorised)
  ranks <- apply(share, 2L, rank)
  if (is.null(dim(ranks))) ranks <- matrix(ranks, nrow = total)
  w <- by_term(ranks)
  n1 <- n_units; n2 <- total - n_units
  u <- w - n1 * (n1 + 1) / 2
  ties <- apply(share, 2L, function(x) { t <- tabulate(match(x, unique(x))); sum(t^3 - t) })
  sigma <- sqrt(outer(n1 * n2 / 12, (total + 1) - ties / (total * (total - 1))))
  z <- u - n1 * n2 / 2
  z <- (z - sign(z) * 0.5) / sigma
  p <- 2 * stats::pnorm(-abs(z))
  p[!(n1 >= min_studies & n2 >= min_studies) | !is.finite(p)] <- NA_real_
  studies_cell <- by_term((counts > 0) + 0L)
  # libraries of the largest study in each cell
  largest <- vapply(seq_along(cl_levels), function(k) { m <- tapply(counts[, k], unit_term, max); as.numeric(m[match(terms, names(m))]) },
                    numeric(length(terms)))
  out[, `:=`(Studies = as.integer(as.vector(studies_cell)), Studies_term = rep(as.integer(n1), length(cl_levels)),
             Largest_study_pct = ifelse(as.vector(n_cell) > 0, 100 * as.vector(largest) / as.vector(n_cell), NA_real_),
             Share_term_pct = 100 * as.vector(mean_term), Share_other_pct = 100 * as.vector(mean_other))]
  out[, `:=`(Difference_pp = Share_term_pct - Share_other_pct, P = as.vector(p))]
  out[, BH := stats::p.adjust(P, "BH")]
  out[, Supported := Studies_term >= min_studies & !is.na(Difference_pp) & (Difference_pp <= 0 | Studies >= min_studies)]
  out[]
}

#' Minimum number of studies behind an enrichment cell or a paired comparison
#' @keywords internal
megabrowser_min_studies <- function() as.integer(getOption("RiboCrypt.megabrowser_min_studies", 3L))

#' Two-group comparison paired within study
#'
#' For every study that has finite values in both groups: difference of the two group medians
#' (after `transform`). Effect = median of these per-study differences. P = two-sided Wilcoxon
#' signed-rank test of the per-study differences against 0, given only with at least
#' `min_paired` studies (below 6 a two-sided signed-rank test cannot reach 0.05); otherwise the
#' effect size stands alone.
#' @param values,rest numeric values of the two groups (libraries)
#' @param study_values,study_rest study per value
#' @param transform function applied to the per-study medians (default identity; `log2` for ratios)
#' @param min_paired integer, default 6
#' @return list(Paired_studies, Study_difference, P)
#' @keywords internal
megabrowser_paired_study_test <- function(values, rest, study_values, study_rest, transform = identity, min_paired = 6L) {
  empty <- list(Paired_studies = 0L, Study_difference = NA_real_, P = NA_real_)
  if (is.null(study_values) || is.null(study_rest) || !length(values) || !length(rest)) return(empty)
  ok_a <- is.finite(values) & !is.na(study_values); ok_b <- is.finite(rest) & !is.na(study_rest)
  a <- tapply(values[ok_a], as.character(study_values[ok_a]), stats::median)
  b <- tapply(rest[ok_b], as.character(study_rest[ok_b]), stats::median)
  shared <- intersect(names(a), names(b))
  if (!length(shared)) return(empty)
  d <- suppressWarnings(transform(as.numeric(a[shared])) - transform(as.numeric(b[shared])))
  d <- d[is.finite(d)]
  if (!length(d)) return(empty)
  p <- if (length(d) >= min_paired && any(d != 0))
    suppressWarnings(stats::wilcox.test(d, mu = 0, exact = FALSE)$p.value) else NA_real_
  list(Paired_studies = length(d), Study_difference = stats::median(d), P = p)
}

#' Study (BioProject) per library from a megabrowser metadata table
#' @param meta data.table with Run and the attribute runIDs (Run, BioProject), or a study-like column
#' @param runs character, libraries
#' @return named character (Run -> study) or NULL when no study id is known
#' @keywords internal
megabrowser_run_studies <- function(meta, runs) {
  ids <- attr(meta, "runIDs")
  study <- if (!is.null(ids) && all(c("Run", "BioProject") %in% names(ids))) as.character(ids$BioProject[match(runs, ids$Run)]) else {
    column <- names(meta)[match(c("bioproject", "study", "project", "study_accession"), tolower(names(meta)))]
    column <- column[!is.na(column)]
    if (length(column) && "Run" %in% names(meta)) as.character(meta[[column[1]]][match(runs, meta$Run)]) else NULL
  }
  if (is.null(study) || all(is.na(study))) return(NULL)
  stats::setNames(study, runs)
}
