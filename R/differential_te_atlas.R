# Differential expression, part 6 (PRIVATE, gated): contrasts of the Translation (TE) atlas release.
#
# The TE atlas of the Ribo / RNA matching project (unpublished) keeps fitted contrasts in
# `<release>/fit_cache/<key>.rds` (written by the gated Translation tab). The Differential page can
# show them with its own views, but ONLY in an unlocked session: every function here is called
# behind `experimental_feature_enabled(session, "translation")`, the product is registered as
# private (the contract refuses it without `allow_private = TRUE`), nothing is copied into public
# products or package data, and the release directory is never listed for a locked session.
# The release is not treated as stable (a strand refresh replaces its tables): values are read
# live from the release the launcher points at and keyed by its build key, never precomputed here.

#' Register the private TE atlas product (no file of its own: always the gated live reader)
#' @keywords internal
rc_register_te_atlas_products <- function() {
  rc_product_register("te_atlas_contrasts", "private/te_atlas_contrasts.fst", version = 1L, private = TRUE,
                      schema = c(key = "character", study = "character", comparison = "character", reference = "character",
                                 n_units = "integer", tested = "logical", model = "character"),
                      description = "PRIVATE: contrasts cached in the Translation atlas release (custom access only)")
}

#' Build key of a TE atlas release (changes when the release is replaced)
#' @keywords internal
differential_te_atlas_key <- function(dir) {
  f <- file.path(dir, "release.json")
  key <- if (file.exists(f)) tryCatch(jsonlite::fromJSON(f)$build_key, error = function(e) NULL)
  paste(if (is.null(key)) "no build key" else key, normalizePath(dir, mustWork = FALSE))
}

#' Contrasts cached in a TE atlas release (gated)
#' @param dir character, release directory (`translation_data_dir()`)
#' @param allow logical, the session is unlocked for the feature "translation"
#' @return data.table(key, study, comparison, reference, n_units, tested, model), provenance attached
#' @keywords internal
differential_te_atlas_contrasts <- function(dir, allow = FALSE) {
  rc_product_get("te_atlas_contrasts", NULL, allow_private = allow, cache_key = differential_te_atlas_key(dir), compute = function() {
    files <- list.files(file.path(dir, "fit_cache"), "\\.rds$", full.names = TRUE)
    rows <- lapply(files, function(f) {
      x <- tryCatch(readRDS(f), error = function(e) NULL)
      if (!is.list(x) || !is.data.frame(x$table)) return(NULL)
      data.table::data.table(key_ = sub("\\.rds$", "", basename(f)), study = paste(unique(as.character(x$units$study)), collapse = ", "),
                             comparison = as.character(x$comparison)[1], reference = as.character(x$reference)[1],
                             n_units = NROW(x$units), tested = !isTRUE(x$descriptive), model = as.character(x$model)[1])
    })
    out <- data.table::rbindlist(rows)
    if (!nrow(out)) out <- data.table::data.table(key_ = character(), study = character(), comparison = character(), reference = character(),
                                                  n_units = integer(), tested = logical(), model = character())
    data.table::setnames(out, "key_", "key")  # `key` is an argument of data.table()
    out[order(study, comparison)]
  })
}

#' One cached TE atlas contrast in the long result layout of the Differential page (gated)
#' @param dir character, release directory
#' @param key character, cache key from differential_te_atlas_contrasts()
#' @param allow logical, the session is unlocked
#' @param alpha numeric, FDR level of the regulation classes
#' @return list(results = long table (contrast_id, measure, id, gene, mean, lfc, se, shrunk, stat, pvalue, padj, class), index rows)
#' @keywords internal
differential_te_atlas_results <- function(dir, key, allow = FALSE, alpha = 0.05) {
  if (!isTRUE(allow)) stop("Custom access only")
  f <- file.path(dir, "fit_cache", paste0(rc_product_safe_key(key), ".rds"))
  x <- readRDS(f)
  t <- data.table::as.data.table(x$table)
  num <- function(col) if (col %in% names(t)) as.numeric(t[[col]]) else rep(NA_real_, nrow(t))
  tested <- !isTRUE(x$descriptive) && any(is.finite(num("FDR")))
  part <- function(measure, mean, lfc, se, pvalue, padj) data.table::data.table(
    contrast_id = key, measure = measure, id = as.character(t$gene_id), gene = as.character(if ("symbol" %in% names(t)) t$symbol else t$gene_id),
    mean = mean, lfc = lfc, se = se, shrunk = NA_real_, stat = if (all(is.na(se))) NA_real_ else lfc / se, pvalue = pvalue, padj = padj, class = NA_character_)
  res <- rbind(part("rna", num("mean_RNA"), num("RNA_log2FC"), NA_real_, NA_real_, num("RNA_FDR")),
               part("ribo", num("mean_Ribo"), num("Ribo_log2FC"), NA_real_, NA_real_, num("Ribo_FDR")),
               part("te", NA_real_, num("deltaTE"), num("SE"), num("pvalue"), num("FDR")))
  res <- res[is.finite(lfc)]
  if (tested) res[measure == "te", class := differential_regulation(num("RNA_FDR"), num("Ribo_FDR"), num("FDR"), num("RNA_log2FC"), num("deltaTE"), alpha)[match(id, as.character(t$gene_id))]]
  n <- table(as.character(x$units$condition))
  index <- res[, .(n_genes = .N, n_sig = if (tested) sum(padj < alpha, na.rm = TRUE) else NA_integer_), by = measure]
  index[, `:=`(study = paste(unique(as.character(x$units$study)), collapse = ", "), contrast_id = key,
               kind = ifelse(measure == "te", "ratio", "modality"), label = paste(x$comparison, "vs", x$reference, "(TE atlas)"),
               n_cmp = as.integer(n[as.character(x$comparison)]), n_ref = as.integer(n[as.character(x$reference)]),
               tested = tested & (measure == "te" | is.finite(n_sig)), design = as.character(x$model)[1], batch = FALSE,
               fit_type = "TE atlas release", stat_scale = NA_real_,
               note = paste0(as.character(x$normalization)[1], "; ", as.character(x$regions)[1], "; ", if (isTRUE(x$paired)) "paired" else "unpaired"))]
  list(results = res, index = index)
}
