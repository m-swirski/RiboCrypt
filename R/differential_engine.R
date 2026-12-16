# Differential expression, part 2: statistics.
#
# Per modality: one negative binomial model per study, design ~ 0 + cell (+ batch), raw integer
# counts, median-of-ratios size factors estimated inside the modality; a contrast is the test of
# (cell_cmp - cell_ref), Benjamini-Hochberg adjusted.
# DEFAULT BACKEND "edger4" (R/differential_backends.R): edgeR >= 4 quasi-likelihood F test,
# glmQLFit(robust = TRUE, legacy = FALSE) + glmQLFTest(contrast). Chosen over the DESeq2 Wald test
# on evidence (phase3/leadC/DE_METHOD.md incl. "C2 follow-up"): with 2-4 replicates per group the
# QL F test holds the nominal FDR in simulations with known truth and calls nothing on
# label-permuted real studies, where the Wald test does not. "deseq2" (this file) stays
# selectable with options(RiboCrypt.differential_method = "deseq2").
# Fold changes: the tested estimate is the backend's maximum-likelihood log2 fold change (edgeR:
# prior count 0.125); the DISPLAYED one is by default its ashr posterior mean (adaptive shrinkage
# on estimate + standard error; differential_backend_shrink()), stored next to it.
# Ratios (TE = Ribo / RNA, disome / Ribo, ...): one pooled model of numerator and denominator
# libraries, ~ 0 + assay:cell, size factors kept per assay; the test is the interaction
# (num_cmp - num_ref) - (den_cmp - den_ref). The interaction estimate is NOT shrunken.
# Arms without replicates get effect sizes only (log2 ratio of normalised means), no p-values.
#
# The ratio model and its invariants (assay-specific size factors, local fit for the pooled DESeq2
# model, unshrunken interaction, calibration check of the test statistic) follow Kornel Labun's
# "deseq-translation-browser" skill (kornel_workspace/experimental/selected_skills/skills/
# deseq-translation-browser/references/deseq-translation.md); the regulation classes follow
# ORFik::DTEG.analysis (Chothani et al. 2019, deltaTE), see differential_regulation().

differential_need_deseq <- function() {
  if (!requireNamespace("DESeq2", quietly = TRUE)) stop("Differential expression needs the DESeq2 package")
  invisible(TRUE)
}

#' Shrinkage estimator available for numeric contrasts ("ashr" or "none")
#' @keywords internal
differential_shrink_type <- function() if (requireNamespace("ashr", quietly = TRUE)) "ashr" else "none"

#' Genes with enough counts to be modelled
#' @param counts integer matrix genes x libraries
#' @param min_count,min_samples a gene needs `min_count` reads in at least `min_samples` libraries
#' @keywords internal
differential_keep_genes <- function(counts, min_count = 10L, min_samples = 2L) {
  rowSums(counts >= min_count) >= min(min_samples, ncol(counts))
}

#' Median-of-ratios size factors of one modality
#'
#' Estimated on the genes passing differential_keep_genes(); when no gene is expressed in every
#' library ("poscounts" case) DESeq2's positive-counts estimator is used; as a last resort the
#' library totals scaled to a geometric mean of 1.
#' @param counts integer matrix genes x libraries
#' @return named numeric
#' @keywords internal
differential_size_factors <- function(counts) {
  differential_need_deseq()
  if (ncol(counts) == 1L) return(stats::setNames(1, colnames(counts)))
  keep <- differential_keep_genes(counts)
  m <- counts[keep, , drop = FALSE]
  sf <- tryCatch(DESeq2::estimateSizeFactorsForMatrix(m), error = function(e) NULL)
  if (is.null(sf) || any(!is.finite(sf)) || any(sf <= 0)) {
    sf <- tryCatch(DESeq2::estimateSizeFactorsForMatrix(m, type = "poscounts"), error = function(e) NULL)
  }
  if (is.null(sf) || any(!is.finite(sf)) || any(sf <= 0)) {
    tot <- pmax(colSums(counts), 1)
    sf <- tot / exp(mean(log(tot)))
  }
  stats::setNames(as.numeric(sf), colnames(counts))
}

# DESeq with a fit-type ladder: a failed trend fit is retried with the next type.
differential_deseq <- function(dds, fit_type = "parametric") {
  ladder <- unique(c(fit_type, "local", "parametric", "mean"))
  err <- NULL
  for (ft in ladder) {
    fit <- tryCatch(suppressMessages(DESeq2::DESeq(dds, fitType = ft, quiet = TRUE)), error = function(e) e)
    if (!inherits(fit, "error")) {
      attr(fit, "fit_type") <- ft
      return(fit)
    }
    err <- fit
  }
  stop("DESeq2 failed: ", conditionMessage(err))
}

#' Backend of the differential models
#'
#' One interface, several engines: a backend `x` is a pair of functions
#' `differential_backend_fit_x(counts, cd, design, size_factors, fit_type)` (returns the model
#' object) and `differential_backend_test_x(fit, w, alpha, shrink)` (returns
#' differential_result_table() for the numeric contrast `w` over `fit$coef`). The default is
#' "edger4" (differential_default_method()); options(RiboCrypt.differential_method =) selects
#' another one. The method is stored in every index row and in the product manifest (parameters),
#' decides the product files (differential_product_id()) and is shown in the provenance badge.
#' @return character(1)
#' @keywords internal
differential_method <- function() {
  m <- getOption("RiboCrypt.differential_method", differential_default_method())
  if (!is.character(m) || length(m) != 1L || is.null(get0(paste0("differential_backend_fit_", m), mode = "function"))) {
    stop("Unknown differential backend '", paste(m, collapse = ", "), "'")
  }
  m
}

#' The default backend: edgeR >= 4 quasi-likelihood ("edger4")
#' @keywords internal
differential_default_method <- function() "edger4"

#' All backends of the engine, the default first
#' @keywords internal
differential_methods <- function() c("edger4", "deseq2", "edger", "limma", "glmgampoi", "deseq2_gp")

#' What a backend is, in words (page text, badge, exports)
#' @param method character(1)
#' @return list(short, model, test, fdr, package)
#' @keywords internal
differential_method_info <- function(method = differential_method()) {
  x <- list(
    edger4 = list(short = "edgeR QL", package = "edgeR",
                  model = "edgeR (version 4) quasi-likelihood negative binomial model",
                  test = "quasi-likelihood F test", fdr = "Benjamini-Hochberg FDR over the genes passing the count filter"),
    edger = list(short = "edgeR QL (trend)", package = "edgeR",
                 model = "edgeR quasi-likelihood negative binomial model with a trended NB dispersion",
                 test = "quasi-likelihood F test", fdr = "Benjamini-Hochberg FDR over the genes passing the count filter"),
    deseq2 = list(short = "DESeq2 Wald", package = "DESeq2", model = "DESeq2 negative binomial model",
                  test = "Wald test", fdr = "Benjamini-Hochberg FDR with DESeq2's independent filtering"),
    deseq2_gp = list(short = "DESeq2 Wald (glmGamPoi)", package = "DESeq2", model = "DESeq2 negative binomial model with glmGamPoi dispersions",
                     test = "Wald test", fdr = "Benjamini-Hochberg FDR with DESeq2's independent filtering"),
    limma = list(short = "limma-voom", package = "limma", model = "limma-voom linear model of log2 counts per million with precision weights",
                 test = "moderated t test", fdr = "Benjamini-Hochberg FDR over the genes passing the count filter"),
    glmgampoi = list(short = "glmGamPoi QL", package = "glmGamPoi", model = "glmGamPoi quasi-likelihood Gamma-Poisson model",
                     test = "quasi-likelihood F test", fdr = "Benjamini-Hochberg FDR over the genes passing the count filter"))
  if (is.null(x[[method]])) list(short = method, package = method, model = method, test = "test", fdr = "Benjamini-Hochberg FDR") else x[[method]]
}

#' Fit the model of one modality (or of a pooled ratio model)
#'
#' @param counts integer matrix genes x libraries (raw counts)
#' @param group character, the cell of every library; only cells with >= 2 libraries enter the
#'  model (a contrast needs replicates in both arms)
#' @param batch character or NULL; added as `+ batch` when it has >= 2 levels and the design stays
#'  full rank
#' @param size_factors named numeric or NULL (estimated on the modelled libraries)
#' @param fit_type dispersion trend ("parametric"; "local" for pooled ratio models; DESeq2 backends)
#' @param method backend, see differential_method()
#' @return list(model, method, groups (named: cell -> coefficient), coef, runs, cd, batch, design,
#'  fit_type, size_factors, n_genes) or NULL when fewer than two replicated cells exist
#' @keywords internal
differential_fit <- function(counts, group, batch = NULL, size_factors = NULL, fit_type = "parametric",
                             min_count = 10L, method = differential_method()) {
  stopifnot(length(group) == ncol(counts))
  n <- table(group)
  ok <- group %in% names(n)[n >= 2L]
  if (data.table::uniqueN(group[ok]) < 2L) return(NULL)
  counts <- counts[, ok, drop = FALSE]; group <- group[ok]
  if (is.null(size_factors)) size_factors <- differential_size_factors(counts)
  size_factors <- size_factors[colnames(counts)]
  keep <- differential_keep_genes(counts, min_count)
  if (sum(keep) < 10L) return(NULL)
  counts <- counts[keep, , drop = FALSE]
  levels <- unique(group)
  cd <- data.frame(group = factor(match(group, levels), labels = paste0("g", seq_along(levels))), row.names = colnames(counts))
  design <- ~ 0 + group
  batch_used <- FALSE
  if (!is.null(batch)) {
    b <- as.character(batch[ok]); b[is.na(b)] <- ""
    if (data.table::uniqueN(b) >= 2L) {
      cd$batch <- factor(match(b, unique(b)), labels = paste0("b", seq_along(unique(b))))
      mm <- stats::model.matrix(~ 0 + group + batch, cd)
      if (qr(mm)$rank == ncol(mm) && nrow(mm) > ncol(mm)) { design <- ~ 0 + group + batch; batch_used <- TRUE }
    }
  }
  if (nrow(cd) <= length(levels) + (if (batch_used) nlevels(cd$batch) - 1L else 0L)) return(NULL)
  storage.mode(counts) <- "integer"
  model <- get(paste0("differential_backend_fit_", method), mode = "function")(counts, cd, design, size_factors, fit_type)
  list(model = model, method = method, groups = stats::setNames(paste0("group", levels(cd$group)), levels),
       coef = colnames(stats::model.matrix(design, cd)), runs = colnames(counts), cd = cd, batch = batch_used,
       design = paste(deparse(design), collapse = ""),
       fit_type = if (is.null(attr(model, "fit_type"))) method else attr(model, "fit_type"), size_factors = size_factors,
       n_genes = nrow(counts))
}

differential_result_table <- function(ids, mean = NA_real_, lfc = NA_real_, se = NA_real_, shrunk = NA_real_,
                                      stat = NA_real_, pvalue = NA_real_, padj = NA_real_) {
  # ids may be NULL (rownames of a 0-row matrix): keep the id column and recycle the scalars to 0 rows
  ids <- as.character(ids)
  n <- length(ids)
  v <- function(x) rep_len(as.numeric(x), n)
  data.table::data.table(id = ids, mean = v(mean), lfc = v(lfc), se = v(se), shrunk = v(shrunk), stat = v(stat),
                         pvalue = v(pvalue), padj = v(padj))
}

#' Test of a weighted sum of cell coefficients
#'
#' @param fit list from differential_fit()
#' @param weights named numeric, cell -> weight (cmp +1, ref -1; interaction: +1, -1, -1, +1)
#' @param alpha numeric, FDR level the independent filtering is optimised for
#' @param shrink logical, add the ashr-shrunken log2 fold change (never for interactions)
#' @return data.table(id, mean, lfc, se, shrunk, stat, pvalue, padj); `mean` is the mean
#'  normalised count over the libraries of the weighted cells
#' @keywords internal
differential_test <- function(fit, weights, alpha = 0.05, shrink = TRUE) {
  if (!all(names(weights) %in% names(fit$groups))) stop("Contrast cell not in the model")
  w <- stats::setNames(numeric(length(fit$coef)), fit$coef)
  w[fit$groups[names(weights)]] <- weights
  tab <- get(paste0("differential_backend_test_", fit$method), mode = "function")(fit, w, alpha, shrink)
  cols <- as.character(fit$cd$group) %in% sub("^group", "", fit$groups[names(weights)])
  norm <- differential_backend_norm(fit)
  tab[, mean := rowMeans(norm[, cols, drop = FALSE])[match(id, rownames(norm))]]
  tab[]
}

# Normalised counts of the modelled libraries (size-factor scaled), any backend
differential_backend_norm <- function(fit) {
  if (is.null(fit$norm)) sweep(differential_backend_counts(fit), 2L, fit$size_factors, "/") else fit$norm
}
differential_backend_counts <- function(fit) {
  if (methods::is(fit$model, "DESeqDataSet")) DESeq2::counts(fit$model) else fit$model$counts
}

# DESeq2 backend (not the default): Wald test, independent filtering, ashr shrinkage of single-modality contrasts.
# lfcShrink types "normal" / "apeglm" are NOT used: they refit on the original counts while
# dispersions and p-values come from the outlier-replaced fit (thelovelab/DESeq2 issue 136, cells
# with >= 7 replicates); ashr works on the reported estimate and standard error only, which are
# consistent with each other.
differential_backend_fit_deseq2 <- function(counts, cd, design, size_factors, fit_type) {
  differential_need_deseq()
  dds <- DESeq2::DESeqDataSetFromMatrix(counts, cd, design)
  DESeq2::sizeFactors(dds) <- as.numeric(size_factors)
  differential_deseq(dds, fit_type)
}

differential_backend_test_deseq2 <- function(fit, w, alpha, shrink) {
  res <- DESeq2::results(fit$model, contrast = w, alpha = alpha, independentFiltering = TRUE)
  shrunk <- rep(NA_real_, nrow(res))
  if (shrink && differential_shrink_type() == "ashr") {
    sh <- tryCatch(suppressMessages(DESeq2::lfcShrink(fit$model, contrast = w, res = res, type = "ashr", quiet = TRUE)),
                   error = function(e) NULL)
    if (!is.null(sh)) shrunk <- sh$log2FoldChange
  }
  differential_result_table(rownames(res), NA_real_, res$log2FoldChange, res$lfcSE, shrunk, res$stat, res$pvalue, res$padj)
}

#' Effect size without a test (an arm has no replicates)
#'
#' log2 of the ratio of mean normalised counts (pseudocount 1), for genes with at least
#' `min_count` raw reads in one arm; no standard error, no p-value.
#' @param counts integer matrix genes x libraries
#' @param cmp,ref character, Runs of the two arms
#' @param size_factors named numeric
#' @keywords internal
differential_effect_only <- function(counts, cmp, ref, size_factors, min_count = 10L) {
  cols <- c(cmp, ref)
  keep <- rowSums(counts[, cols, drop = FALSE] >= min_count) >= 1L
  norm <- sweep(counts[keep, cols, drop = FALSE], 2L, size_factors[cols], "/")
  a <- rowMeans(norm[, cmp, drop = FALSE]); b <- rowMeans(norm[, ref, drop = FALSE])
  differential_result_table(rownames(norm), rowMeans(norm), log2((a + 1) / (b + 1)))
}

#' Pooled numerator / denominator model of a ratio measure (TE and friends)
#'
#' @param num,den integer matrices genes x libraries of the two assays (raw counts)
#' @param num_group,den_group character, cell of every library (labels shared by the assays:
#'  the biological cell)
#' @param num_sf,den_sf named numeric, size factors estimated inside each assay
#' @return fit as differential_fit(), cells named "num\\r<cell>" / "den\\r<cell>"
#' @keywords internal
differential_fit_ratio <- function(num, den, num_group, den_group, num_sf, den_sf, fit_type = "local",
                                   min_count = 10L) {
  ids <- intersect(rownames(num), rownames(den))
  num <- num[ids, , drop = FALSE]; den <- den[ids, , drop = FALSE]
  keep <- differential_keep_genes(num, min_count) & differential_keep_genes(den, min_count)
  if (sum(keep) < 10L) return(NULL)
  colnames(num) <- paste0("num\r", colnames(num)); colnames(den) <- paste0("den\r", colnames(den))
  names(num_sf) <- paste0("num\r", names(num_sf)); names(den_sf) <- paste0("den\r", names(den_sf))
  counts <- cbind(num[keep, , drop = FALSE], den[keep, , drop = FALSE])
  differential_fit(counts, c(paste0("num\r", num_group), paste0("den\r", den_group)),
                   size_factors = c(num_sf, den_sf)[colnames(counts)], fit_type = fit_type, min_count = 0L)
}

#' Regulation classes from the RNA, Ribo and TE tests of a contrast
#'
#' Classes from which of the RNA, Ribo and TE tests are significant and their directions, as in
#' ORFik::DTEG.analysis(complex.categories = TRUE) (based on: Chothani et al. 2019, deltaTE)
#' with explicit names (ORFik name in brackets):
#'  - "Translation": TE and Ribo significant, RNA not [Translation]
#'  - "Forwarded": RNA and Ribo significant, TE not: the mRNA change is passed on [Forwarded]
#'  - "Intensified": all three significant, TE in the direction of RNA [mRNA abundance]
#'  - "Buffered": TE and RNA significant, and Ribo not, or TE opposite to RNA [Buffering, Inverse]
#'  - "mRNA only": RNA significant alone (Ribo follows too weakly to tell) [Expression]
#'  - "Ribo only" / "TE only": one test significant alone [No change in ORFik]
#'  - "No change"; "Not tested" when a test is missing (filtered gene or no replicates)
#' @param rna_padj,ribo_padj,te_padj numeric adjusted p-values
#' @param rna_lfc,te_lfc numeric log2 fold changes
#' @param alpha numeric FDR threshold
#' @return character
#' @keywords internal
differential_regulation <- function(rna_padj, ribo_padj, te_padj, rna_lfc, te_lfc, alpha = 0.05) {
  r <- !is.na(rna_padj) & rna_padj < alpha; f <- !is.na(ribo_padj) & ribo_padj < alpha
  t <- !is.na(te_padj) & te_padj < alpha
  same <- !is.na(rna_lfc * te_lfc) & rna_lfc * te_lfc > 0
  out <- rep("No change", length(r))
  out[t & f & !r] <- "Translation"
  out[!t & f & r] <- "Forwarded"
  out[t & f & r & same] <- "Intensified"
  out[t & r & (!f | !same)] <- "Buffered"
  out[!t & !f & r] <- "mRNA only"
  out[!t & f & !r] <- "Ribo only"
  out[t & !f & !r] <- "TE only"
  out[is.na(te_padj) & is.na(rna_padj) & is.na(ribo_padj)] <- "Not tested"
  out
}

#' Levels of the regulation classes, in legend order
#' @keywords internal
differential_regulation_levels <- function() {
  c("Translation", "Intensified", "Buffered", "Forwarded", "mRNA only", "Ribo only", "TE only", "No change", "Not tested")
}

#' Map the classes to the names ORFik::DTEG.analysis(complex.categories = TRUE) uses
#' @keywords internal
differential_regulation_orfik <- function(class, rna_lfc = NULL, te_lfc = NULL, ribo_sig = NULL) {
  out <- c(Translation = "Translation", Forwarded = "Forwarded", Intensified = "mRNA abundance", Buffered = "Buffering",
           `mRNA only` = "Expression", `Ribo only` = "No change", `TE only` = "No change", `No change` = "No change",
           `Not tested` = "No change")[class]
  if (!is.null(ribo_sig)) out[class == "Buffered" & ribo_sig] <- "Inverse"
  unname(out)
}

# Sanity outputs -----------------------------------------------------------------------------------

#' PCA and sample correlation of one modality (log2 normalised counts, most variable genes)
#' @param counts integer matrix genes x libraries
#' @param size_factors named numeric
#' @param top integer, number of most variable genes
#' @param max_cor integer, no correlation matrix above this many libraries
#' @return list(pca = data.table(Run, PC1, PC2), var = percent variance of PC1 and PC2, cor = matrix or NULL)
#' @keywords internal
differential_sample_qc <- function(counts, size_factors, top = 500L, max_cor = 80L) {
  keep <- differential_keep_genes(counts)
  x <- log2(sweep(counts[keep, , drop = FALSE], 2L, size_factors[colnames(counts)], "/") + 1)
  na <- data.table::data.table(Run = colnames(counts), PC1 = NA_real_, PC2 = NA_real_)
  if (ncol(x) < 3L || nrow(x) < 10L) return(list(pca = na, var = c(NA_real_, NA_real_), cor = NULL))
  v <- matrixStats::rowVars(x)
  x <- x[utils::head(order(-v), top), , drop = FALSE]
  pc <- tryCatch(stats::prcomp(t(x), center = TRUE, scale. = FALSE), error = function(e) NULL)
  if (is.null(pc) || ncol(pc$x) < 2L) return(list(pca = na, var = c(NA_real_, NA_real_), cor = NULL))
  var <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  list(pca = data.table::data.table(Run = colnames(x), PC1 = pc$x[, 1], PC2 = pc$x[, 2]), var = var[1:2],
       cor = if (ncol(x) <= max_cor) stats::cor(x, method = "spearman"))
}

#' Dispersion summary of a fitted model: gene-wise estimates and the fitted trend in mean bins
#'
#' One table for every backend that estimates a gene-wise dispersion; `kind` says which quantity:
#'  - "nb" (deseq2, deseq2_gp): negative binomial dispersion: gene-wise estimate, fitted trend,
#'    final (shrunken) value.
#'  - "ql" (edger4, edger): quasi-likelihood dispersion = residual deviance / residual degrees of
#'    freedom of the NB model (1 = the NB model fits exactly): gene-wise raw value, the prior
#'    (trend over abundance) the genes are squeezed towards, and the posterior value used by the F
#'    test. `nb_dispersion` is the NB dispersion under it (edger4: one common value; edger: median of
#'    the trend), `df_prior` the median prior degrees of freedom (how strongly genes are squeezed).
#' limma and glmGamPoi have no summary (NULL).
#' @param fit list from differential_fit()
#' @param bins integer
#' @return data.table(mean, gene_median, gene_q10, gene_q90, trend, final_median, n, kind,
#'  nb_dispersion, df_prior) or NULL
#' @keywords internal
differential_dispersion_summary <- function(fit, bins = 40L) {
  if (methods::is(fit$model, "DESeqDataSet")) {
    md <- S4Vectors::mcols(fit$model)
    d <- data.table::data.table(mean = md$baseMean, gene = md$dispGeneEst, trend = md$dispFit, final = md$dispersion)
    d <- d[is.finite(mean) & mean > 0 & is.finite(gene) & gene > 1e-7]
    kind <- "nb"; nb <- NA_real_; dfp <- NA_real_
  } else if (fit$method %in% c("edger4", "edger") && !is.null(fit$model$fit)) {
    f <- fit$model$fit
    dev <- if (is.null(f$deviance.adj)) f$deviance else f$deviance.adj
    df <- if (!is.null(f$df.residual.adj)) f$df.residual.adj else if (!is.null(f$df.residual.zeros)) f$df.residual.zeros else f$df.residual
    prior <- if (is.null(f$s2.prior)) f$var.prior else f$s2.prior
    post <- if (is.null(f$s2.post)) f$var.post else f$s2.post
    if (is.null(dev) || is.null(prior) || is.null(post)) return(NULL)
    d <- data.table::data.table(mean = rowMeans(differential_backend_norm(fit)), gene = dev / df,
                                trend = rep_len(as.numeric(prior), length(dev)), final = as.numeric(post))
    d <- d[is.finite(mean) & mean > 0 & is.finite(gene) & df > 0.05]
    d[, gene := pmax(gene, 1e-3)]  # exact fits (deviance 0) stay visible on the log axis
    kind <- "ql"; nb <- stats::median(as.numeric(f$dispersion), na.rm = TRUE)
    dfp <- stats::median(as.numeric(f$df.prior), na.rm = TRUE)
  } else return(NULL)
  if (!nrow(d)) return(NULL)
  d[, bin := cut(log10(mean), bins, labels = FALSE)]
  out <- d[, .(mean = 10^mean(log10(mean)), gene_median = stats::median(gene), gene_q10 = stats::quantile(gene, 0.1, names = FALSE),
               gene_q90 = stats::quantile(gene, 0.9, names = FALSE), trend = stats::median(trend, na.rm = TRUE),
               final_median = stats::median(final, na.rm = TRUE), n = .N), by = bin][order(mean)][, bin := NULL]
  out[, `:=`(kind = kind, nb_dispersion = nb, df_prior = dfp)]
  out[]
}

#' Scale of a test statistic on the z / t scale (MAD); about 1 for a calibrated test with few true effects
#' @keywords internal
differential_stat_scale <- function(stat) {
  stat <- stat[is.finite(stat)]
  if (length(stat) < 50L) NA_real_ else stats::mad(stat)
}
