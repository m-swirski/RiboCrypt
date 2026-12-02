# Differential expression, extra backends of the engine (R/differential_engine.R).
#
# Selected with options(RiboCrypt.differential_method = "<x>"); the default is "edger4"
# (differential_default_method()); "deseq2" lives in the engine file. All backends receive the SAME inputs: the filtered integer count matrix, the sample
# table, the design (~ 0 + group (+ batch)) and the size factors chosen by the engine, so the
# normalisation is identical and only the dispersion model and the test differ:
#
#  edger      edgeR quasi-likelihood: NB trend dispersion (estimateDisp), glmQLFit(robust = TRUE),
#             glmQLFTest(contrast = w). Small-sample F test with moderated QL dispersion.
#  edger4     THE DEFAULT. The edgeR v4 pipeline (Chen et al. 2025): no estimateDisp; glmQLFit(legacy = FALSE)
#             takes one NB dispersion from the most highly expressed genes and puts all gene-wise
#             variation into the moderated QL dispersion (bias-adjusted deviances). Same test.
#             About 40% less time than "edger" on real studies, near-identical calls.
#  limma      limma-voom: precision weights from the mean-variance trend, lmFit, contrasts.fit,
#             eBayes(robust = TRUE). Moderated t.
#  glmgampoi  glmGamPoi::glm_gp + test_de: Gamma-Poisson GLM with quasi-likelihood F test.
#  deseq2_gp  DESeq2 with fitType = "glmGamPoi" (glmGamPoi dispersions) and the Wald test of the
#             numeric contrast. DESeq2 recommends the LRT with this fit type, but its LRT tests a
#             reduced DESIGN, not a numeric contrast of a cell-means model (one refit of the full
#             and the reduced model per contrast would be needed), so the Wald test is kept.
#             Cook's outlier replacement is switched off (minReplicatesForReplace = Inf).
#
# All of them take any numeric contrast over the model coefficients, so the single-modality
# contrast (+1 -1) and the pooled ratio / TE interaction (+1 -1 -1 +1) run through the same code.
# Effective library sizes are the size factors times one constant (geometric mean of the library
# totals): the constant cancels in every contrast and only sets the scale of the abundance trend.
# In the pooled ratio model the size factors are per assay (differential_fit_ratio()).
#
# Reported columns: lfc = log2 fold change; stat = signed statistic on the t scale (edgeR,
# glmGamPoi: sign(lfc) * sqrt(F), the moderated t of a one-degree-of-freedom contrast; limma:
# moderated t); se = lfc / stat (the standard error implied by the moderated statistic);
# padj = Benjamini-Hochberg over the tested genes (no independent filtering: the engine already
# removed low-count genes). shrunk = ashr posterior mean, see differential_backend_shrink().
#
# Paired designs (the same biological sample in two assays or two conditions): with limma, the
# pairing can be modelled as a random effect, limma::duplicateCorrelation(v, X, block = sample)
# followed by lmFit(v, X, block = sample, correlation = consensus) (two voom rounds); with the
# GLM backends the pair must be a fixed blocking term (the engine's `+ batch`). The engine does
# not pass a pairing variable today, so no backend uses it.

differential_backend_need <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Differential backend needs the ", pkg, " package")
  invisible(TRUE)
}

# Which backends can run in this R session
differential_backends_available <- function() {
  need <- list(deseq2 = "DESeq2", edger = "edgeR", edger4 = "edgeR", limma = c("limma", "edgeR"),
               glmgampoi = "glmGamPoi", deseq2_gp = c("DESeq2", "glmGamPoi"))
  names(need)[vapply(need, function(p) all(vapply(p, requireNamespace, logical(1), quietly = TRUE)), logical(1))]
}

# Effective library sizes proportional to the engine's size factors
differential_backend_lib_size <- function(counts, size_factors) {
  tot <- pmax(colSums(counts), 1)
  as.numeric(size_factors) * exp(mean(log(tot))) / exp(mean(log(as.numeric(size_factors))))
}

differential_backend_weights <- function(w, coef) {
  if (is.null(names(w))) {
    stopifnot(length(w) == length(coef))
    return(as.numeric(w))
  }
  if (!all(names(w) %in% coef)) stop("Contrast names are not model coefficients")
  out <- stats::setNames(numeric(length(coef)), coef)
  out[names(w)] <- w
  as.numeric(out)
}

#' Shrunken log2 fold changes of a non-DESeq2 backend (ashr)
#'
#' ashr with a normal likelihood and a normal mixture prior, as DESeq2::lfcShrink(type = "ashr").
#' The moderated t / F tests have heavier tails than a normal, so the standard error handed to
#' ashr is the one that reproduces the reported p-value under a normal, |lfc| / |z(p)|: genes
#' with few residual degrees of freedom are not over-trusted. NA when ashr is missing or fails.
#' @param lfc,pvalue numeric
#' @return numeric
#' @keywords internal
differential_backend_shrink <- function(lfc, pvalue) {
  out <- rep(NA_real_, length(lfc))
  if (!requireNamespace("ashr", quietly = TRUE)) return(out)
  z <- abs(stats::qnorm(pmax(pvalue, 1e-300) / 2))
  se <- abs(lfc) / z
  ok <- is.finite(lfc) & is.finite(se) & se > 0
  if (sum(ok) < 10L) return(out)
  fit <- tryCatch(ashr::ash(lfc[ok], se[ok], mixcompdist = "normal", method = "shrink"), error = function(e) NULL)
  if (!is.null(fit)) out[ok] <- fit$result$PosteriorMean
  out
}

differential_backend_table <- function(ids, lfc, stat, pvalue, shrink) {
  se <- abs(lfc / stat)
  se[!is.finite(se)] <- NA_real_
  differential_result_table(ids, NA_real_, lfc, se, if (shrink) differential_backend_shrink(lfc, pvalue) else NA_real_,
                            stat, pvalue, stats::p.adjust(pvalue, "BH"))
}

# edgeR quasi-likelihood ---------------------------------------------------------------------------

differential_backend_fit_edger <- function(counts, cd, design, size_factors, fit_type) {
  differential_backend_need("edgeR")
  X <- stats::model.matrix(design, cd)
  y <- edgeR::DGEList(counts, lib.size = differential_backend_lib_size(counts, size_factors))
  y <- edgeR::estimateDisp(y, X)
  list(counts = counts, X = X, fit = edgeR::glmQLFit(y, X, robust = TRUE), trend = y$trended.dispersion,
       ave_log_cpm = y$AveLogCPM)
}

differential_backend_test_edger <- function(fit, w, alpha, shrink) {
  m <- fit$model
  tab <- edgeR::glmQLFTest(m$fit, contrast = differential_backend_weights(w, colnames(m$X)))$table
  differential_backend_table(rownames(m$counts), tab$logFC, sign(tab$logFC) * sqrt(pmax(tab$F, 0)), tab$PValue, shrink)
}

differential_backend_fit_edger4 <- function(counts, cd, design, size_factors, fit_type) {
  differential_backend_need("edgeR")
  if (utils::packageVersion("edgeR") < "4.0.0") stop("Backend 'edger4' needs edgeR >= 4")
  X <- stats::model.matrix(design, cd)
  y <- edgeR::DGEList(counts, lib.size = differential_backend_lib_size(counts, size_factors))
  list(counts = counts, X = X, fit = edgeR::glmQLFit(y, X, robust = TRUE, legacy = FALSE))
}

differential_backend_test_edger4 <- function(fit, w, alpha, shrink) differential_backend_test_edger(fit, w, alpha, shrink)

# limma-voom ---------------------------------------------------------------------------------------

differential_backend_fit_limma <- function(counts, cd, design, size_factors, fit_type) {
  differential_backend_need("limma")
  X <- stats::model.matrix(design, cd)
  v <- limma::voom(counts, X, lib.size = differential_backend_lib_size(counts, size_factors))
  list(counts = counts, X = X, fit = limma::lmFit(v, X))
}

differential_backend_test_limma <- function(fit, w, alpha, shrink) {
  m <- fit$model
  cf <- limma::contrasts.fit(m$fit, contrasts = matrix(differential_backend_weights(w, colnames(m$X)), ncol = 1L,
                                                       dimnames = list(colnames(m$X), "contrast")))
  eb <- limma::eBayes(cf, robust = TRUE)
  differential_backend_table(rownames(m$counts), eb$coefficients[, 1L], eb$t[, 1L], eb$p.value[, 1L], shrink)
}

# glmGamPoi ----------------------------------------------------------------------------------------

differential_backend_fit_glmgampoi <- function(counts, cd, design, size_factors, fit_type) {
  differential_backend_need("glmGamPoi")
  X <- stats::model.matrix(design, cd)
  gp <- glmGamPoi::glm_gp(counts, design = X, size_factors = as.numeric(size_factors), on_disk = FALSE)
  list(counts = counts, X = X, fit = gp)
}

differential_backend_test_glmgampoi <- function(fit, w, alpha, shrink) {
  m <- fit$model
  wv <- differential_backend_weights(w, colnames(m$X))
  # A cell with only zeros has no finite estimate (the coefficient runs to about -1e8): the fold
  # change is capped at glmGamPoi's default, |log2 FC| <= 10; the F test is not affected.
  tab <- glmGamPoi::test_de(m$fit, contrast = wv, max_lfc = 10)
  differential_backend_table(rownames(m$counts), tab$lfc, sign(tab$lfc) * sqrt(pmax(tab$f_statistic, 0)), tab$pval, shrink)
}

# DESeq2 with glmGamPoi dispersions ----------------------------------------------------------------

differential_backend_fit_deseq2_gp <- function(counts, cd, design, size_factors, fit_type) {
  differential_need_deseq()
  differential_backend_need("glmGamPoi")
  dds <- DESeq2::DESeqDataSetFromMatrix(counts, cd, design)
  DESeq2::sizeFactors(dds) <- as.numeric(size_factors)
  fit <- withCallingHandlers(
    suppressMessages(DESeq2::DESeq(dds, fitType = "glmGamPoi", test = "Wald", quiet = TRUE, minReplicatesForReplace = Inf)),
    warning = function(cond) if (grepl("glmGamPoi dispersion estimator", conditionMessage(cond))) invokeRestart("muffleWarning"))
  attr(fit, "fit_type") <- "glmGamPoi"
  fit
}

differential_backend_test_deseq2_gp <- function(fit, w, alpha, shrink) differential_backend_test_deseq2(fit, w, alpha, shrink)
