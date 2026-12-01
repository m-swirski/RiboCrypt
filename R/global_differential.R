# Differential comparisons for the "Global / differential" level: two groups of an rc_subset
# (reference, comparison) compared on library metrics, gene-level counts and codon dwell times.
# Differences are always comparison minus reference. "Within study" keeps only the studies
# (BioProjects) holding libraries of both groups and compares inside them: raw pause and dwell
# scores reflect lab protocol (arrest drug, nuclease), so across-study differences mix biology
# with protocol (paper, Supplementary Fig. 2H and Fig. 2H).

#' Libraries of two groups, optionally restricted to studies containing both
#' @param tab data.table(Run, group, study)
#' @param ref,cmp character, group names
#' @param within_study logical
#' @return tab subset with group as character
#' @keywords internal
global_pair_table <- function(tab, ref, cmp, within_study = FALSE) {
  if (identical(ref, cmp)) stop("Select two different groups")
  x <- data.table::as.data.table(tab)[as.character(group) %in% c(ref, cmp)]
  x[, group := as.character(group)]
  if (within_study) {
    both <- x[, .(ok = all(c(ref, cmp) %in% group)), by = study][ok == TRUE, study]
    x <- x[study %in% both]
  }
  x
}

#' Centre values within study (subtract the study median of the libraries compared)
#' @keywords internal
global_centre_by_study <- function(v, study) v - stats::ave(v, study, FUN = function(z) stats::median(z, na.rm = TRUE))

#' Per-metric difference between two groups with a Wilcoxon test
#' @param values data.table(Run, group, study, <metrics>)
#' @param metrics character, metric columns
#' @param ref,cmp character, group names
#' @param within_study logical, compare only inside studies holding both groups; values are
#'  study-centred before the test and `difference` is the median of per-study median differences
#' @return data.table(metric, n_ref, n_cmp, n_studies, median_ref, median_cmp, difference, p_value, fdr)
#' @keywords internal
global_metric_diff <- function(values, metrics, ref, cmp, within_study = FALSE) {
  x <- global_pair_table(values, ref, cmp, within_study)
  res <- data.table::rbindlist(lapply(metrics, function(m) {
    d <- x[is.finite(get(m)), .(group, study, v = get(m))]
    a <- d[group == ref, v]; b <- d[group == cmp, v]
    out <- data.table::data.table(metric = m, n_ref = length(a), n_cmp = length(b),
                                  n_studies = data.table::uniqueN(d$study),
                                  median_ref = if (length(a)) stats::median(a) else NA_real_,
                                  median_cmp = if (length(b)) stats::median(b) else NA_real_,
                                  difference = NA_real_, p_value = NA_real_)
    if (!length(a) || !length(b)) return(out)
    if (within_study) {
      per <- d[, .(dif = stats::median(v[group == cmp]) - stats::median(v[group == ref])), by = study]
      out$difference <- stats::median(per$dif, na.rm = TRUE)
      d[, v := global_centre_by_study(v, study)]
      a <- d[group == ref, v]; b <- d[group == cmp, v]
    } else out$difference <- out$median_cmp - out$median_ref
    if (length(a) >= 2L && length(b) >= 2L) {
      out$p_value <- suppressWarnings(stats::wilcox.test(b, a, exact = FALSE)$p.value)
    }
    out
  }))
  res[, fdr := stats::p.adjust(p_value, "BH")]
  res[order(p_value, -abs(difference), na.last = TRUE)]
}

#' Gene-level difference between two groups of libraries (Welch t-test on log2 CPM)
#'
#' Fast, approximate and Ribo-only: each library is one observation. With `within_study`
#' each gene's log2 CPM is centred per study first, so the difference is a within-study
#' estimate (the t-test then ignores the degrees of freedom used by the centring).
#' @param gene_counts numeric matrix, rownames = genes, colnames = Runs
#' @param tab data.table(Run, group, study)
#' @param ref,cmp character, group names
#' @param within_study logical
#' @param min_cpm numeric, minimum mean CPM over the compared libraries
#' @param fdr,min_lfc numeric, thresholds for "Significant"
#' @return data.table in the format of DEG_plot (id, LFC, meanCounts, Regulation, contrast) +
#'  pvalue, padj, n_ref, n_cmp
#' @keywords internal
global_gene_diff <- function(gene_counts, tab, ref, cmp, within_study = FALSE,
                             min_cpm = 1, fdr = 0.05, min_lfc = 0.5) {
  x <- global_pair_table(tab, ref, cmp, within_study)
  x <- x[Run %in% colnames(gene_counts)]
  i1 <- match(x[group == ref, Run], colnames(gene_counts)); i2 <- match(x[group == cmp, Run], colnames(gene_counts))
  if (length(i1) < 2L || length(i2) < 2L) stop("Each group needs at least two libraries with counts",
                                               if (within_study) " in studies holding both groups")
  counts <- gene_counts[, c(i1, i2), drop = FALSE]
  cpm <- sweep(counts, 2L, pmax(colSums(counts), 1) / 1e6, "/")
  keep <- rowMeans(cpm) >= min_cpm
  lc <- log2(cpm[keep, , drop = FALSE] + 1)
  if (within_study) {
    st <- x$study[match(colnames(lc), x$Run)]
    for (s in unique(st)) {
      j <- which(st == s)
      lc[, j] <- lc[, j, drop = FALSE] - rowMeans(lc[, j, drop = FALSE])
    }
  }
  a <- seq_along(i1); b <- length(i1) + seq_along(i2)
  m1 <- rowMeans(lc[, a, drop = FALSE]); m2 <- rowMeans(lc[, b, drop = FALSE])
  v1 <- matrixStats::rowVars(lc[, a, drop = FALSE]); v2 <- matrixStats::rowVars(lc[, b, drop = FALSE])
  s1 <- v1 / length(a); s2 <- v2 / length(b); se <- sqrt(s1 + s2)
  df <- (s1 + s2)^2 / (s1^2 / (length(a) - 1) + s2^2 / (length(b) - 1))
  t <- (m2 - m1) / se
  p <- 2 * stats::pt(-abs(t), df)
  p[!is.finite(p)] <- NA_real_
  out <- data.table::data.table(id = rownames(lc), LFC = round(m2 - m1, 3),
                                meanCounts = round(rowMeans(cpm[keep, , drop = FALSE]), 2),
                                pvalue = p, padj = stats::p.adjust(p, "BH"),
                                n_ref = length(a), n_cmp = length(b))
  out[, Regulation := ifelse(!is.na(padj) & padj < fdr & abs(LFC) >= min_lfc, "Significant", "No change")]
  out[, contrast := paste0("Comparison: ", cmp, " vs ", ref)]
  out[order(pvalue, na.last = TRUE)]
}

global_dwell_cache <- new.env(parent = emptyenv())

#' Read a per-library codon dwell coefficient table (columns Run, window, offset, codon, beta, se)
#'
#' The location comes from options(RiboCrypt.dwell_store =); the table is cached per process.
#' @param path character, fst file
#' @param window character, model window holding the E/P/A offsets
#' @return data.table
#' @keywords internal
global_dwell_read <- function(path, window = "EPA") {
  key <- paste(normalizePath(path, mustWork = TRUE), file.mtime(path), window)
  if (!identical(global_dwell_cache$key, key)) {
    d <- fst::read_fst(path, columns = c("Run", "window", "offset", "codon", "beta", "se"), as.data.table = TRUE)
    wanted <- window
    global_dwell_cache$value <- d[d$window == wanted]
    global_dwell_cache$key <- key
  }
  global_dwell_cache$value
}

#' Location of the dwell store for a collection (option may be a single path or named by collection)
#' @keywords internal
global_dwell_path <- function(collection_name, option = getOption("RiboCrypt.dwell_store")) {
  if (is.null(option) || !length(option)) return(NULL)
  if (!is.null(names(option))) option <- option[names(option) == collection_name]
  if (length(option) != 1L || is.na(option)) return(NULL)
  p <- path.expand(option)
  if (file.exists(p) && !dir.exists(p)) p else NULL
}

#' Codon dwell difference between two groups at the E, P and A sites
#'
#' Per library, `beta` is a log dwell time relative to the other codons of the library, so only
#' differences are interpreted. Within a study the arm means are subtracted; across studies the
#' per-study differences are averaged. z = difference / standard error from the coefficient
#' standard errors (technical spread only, not a P value).
#' @param coef data.table(Run, offset, codon, beta, se)
#' @param tab data.table(Run, group, study)
#' @param ref,cmp character, group names
#' @param within_study logical
#' @param sites named integer, offset of each site in the model window (E = -2, P = -1, A = 0)
#' @return data.table(site, codon, aa, difference, z, n_ref, n_cmp, n_studies)
#' @keywords internal
global_dwell_diff <- function(coef, tab, ref, cmp, within_study = TRUE,
                              sites = c(E = -2L, P = -1L, A = 0L)) {
  x <- global_pair_table(tab, ref, cmp, within_study)
  if (!within_study) x[, study := "all"]
  d <- coef[Run %in% x$Run & offset %in% sites & is.finite(beta)]
  if (!nrow(d)) stop("No dwell coefficients for the libraries of these groups")
  d <- merge(d, x[, .(Run, group, study)], by = "Run")
  d[, site := names(sites)[match(offset, sites)]]
  arm <- d[, .(m = mean(beta), s = sqrt(sum(se^2, na.rm = TRUE)) / .N, n = .N),
           by = .(study, site, codon, group)]
  w <- data.table::dcast(arm, study + site + codon ~ group, value.var = c("m", "s", "n"))
  need <- paste0("m_", c(ref, cmp))
  if (!all(need %in% names(w))) stop("Both groups need dwell coefficients")
  w <- w[is.finite(get(need[1])) & is.finite(get(need[2]))]
  w[, dif := get(paste0("m_", cmp)) - get(paste0("m_", ref))]
  w[, se := sqrt(get(paste0("s_", cmp))^2 + get(paste0("s_", ref))^2)]
  res <- w[, .(difference = mean(dif), se = sqrt(sum(se^2)) / .N,
               n_ref = sum(get(paste0("n_", ref))), n_cmp = sum(get(paste0("n_", cmp))), n_studies = .N),
           by = .(site, codon)]
  res[, z := ifelse(se > 0, difference / se, NA_real_)] # reference codon of the model: se = 0
  res[, aa := as.character(Biostrings::GENETIC_CODE[codon])]
  res[, site := factor(site, levels = c("E", "P", "A"))]
  res[order(site, aa, codon), .(site, codon, aa, difference, z, n_ref, n_cmp, n_studies)]
}
