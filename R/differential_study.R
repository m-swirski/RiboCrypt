# Differential expression, part 3: one study end to end, and its products.
#
#  differential_study_inputs()   experiments + count tables + design of a study (all modalities)
#  differential_study_compute()  contrasts -> models -> long result table + index + sanity outputs
#  differential_study_get()      the three keyed products through the contract (precomputed or live)
#
# Products (collection scope, staged or in `<collection>/app_products/`):
#  differential_index    differential/<study>.index.fst     one row per contrast x measure
#  differential_results  differential/<study>.results.fst   one row per contrast x measure x gene,
#                        sorted so that the index row_from / row_to address one block
#  differential_qc       differential/<study>.qc.rds        samples, PCA, correlations, dispersion
#  differential_catalog  differential_catalog.fst           all index rows of the built studies
#  differential_studies  differential_studies.fst           build status per study (incl. skipped)

#' Register the differential products
#' @keywords internal
rc_register_differential_products <- function() {
  index <- c(study = "character", contrast_id = "character", measure = "character", kind = "character",
             label = "character", factor = "character", cmp = "character", ref = "character", stratum = "character",
             n_cmp = "integer", n_ref = "integer", tested = "logical", n_genes = "integer", n_sig = "integer",
             row_from = "integer", row_to = "integer", design = "character", batch = "logical",
             fit_type = "character", shrink = "character", stat_scale = "numeric", note = "character")
  rc_product_register("differential_index", "differential/%s.index.fst", version = 1L, schema = index,
                      description = "Study contrasts: one row per contrast x measure (arms, model, tests)")
  rc_product_register("differential_results", "differential/%s.results.fst", version = 1L,
                      schema = c(contrast_id = "character", measure = "character", id = "character", gene = "character",
                                 mean = "numeric", lfc = "numeric", se = "numeric", shrunk = "numeric", stat = "numeric",
                                 pvalue = "numeric", padj = "numeric", class = "character"),
                      description = "Study contrasts: DESeq2 results per contrast x measure x gene")
  rc_product_register("differential_qc", "differential/%s.qc.rds", version = 1L, format = "rds",
                      schema = c(samples = "data.frame", dispersion = "any", cor = "any", pca_var = "any", params = "list"),
                      description = "Study contrasts: samples, size factors, PCA, correlations, dispersion")
  rc_product_register("differential_catalog", "differential_catalog.fst", version = 1L, schema = index,
                      description = "All study contrasts of a collection (picker)")
  rc_product_register("differential_studies", "differential_studies.fst", version = 1L,
                      schema = c(study = "character", status = "character", reason = "character", n_contrasts = "integer",
                                 n_tested = "integer", modalities = "character", n_libraries = "integer", seconds = "numeric"),
                      description = "Differential build status per study")
  invisible()
}

differential_cache <- new.env(parent = emptyenv())

# Small file-backed tables cached per process by path + mtime
differential_cached_read <- function(path, reader) {
  key <- paste(normalizePath(path, mustWork = FALSE), file.mtime(path))
  if (is.null(differential_cache[[key]])) assign(key, reader(path), envir = differential_cache)
  differential_cache[[key]]
}

#' Design columns of libraries from metadata tables (curated sheets as csv)
#'
#' @param runs character
#' @param sources character, csv files with Run and the design columns (FINAL_LIST.csv of each
#'  pipeline); rows with KEEP = FALSE are left out. Default: options(RiboCrypt.differential_metadata =)
#' @return data.table(Run, LIBRARYTYPE, <design columns>) or NULL without sources
#' @keywords internal
differential_metadata <- function(runs, sources = getOption("RiboCrypt.differential_metadata")) {
  sources <- sources[file.exists(path.expand(as.character(sources)))]
  if (!length(sources)) return(NULL)
  cols <- c("Run", "BioProject", "LIBRARYTYPE", "KEEP", differential_bio_factors(), differential_protocol_factors(), "REPLICATE", "BATCH")
  tabs <- lapply(path.expand(sources), function(f) differential_cached_read(f, function(p) {
    head <- names(data.table::fread(p, nrows = 0L))
    x <- data.table::fread(p, select = intersect(cols, head), colClasses = "character", showProgress = FALSE)
    if ("KEEP" %in% names(x)) x <- x[toupper(KEEP) %in% c("TRUE", "T", "1")]
    x
  }))
  x <- data.table::rbindlist(tabs, fill = TRUE)
  x <- x[Run %in% runs]
  unique(x, by = c("Run", "LIBRARYTYPE"))
}

#' Experiments of a study by modality
#'
#' The Ribo-seq experiment carries the study name; companions are `<study>_RNA-seq`,
#' `<study>_disome`, `<study>_SSU`.
#' @param study character, study (Ribo experiment) name
#' @param available character, names of the experiments that exist
#' @return named character, modality -> experiment name
#' @keywords internal
differential_study_experiments <- function(study, available) {
  cand <- c(ribo = study, rna = paste0(study, "_RNA-seq"), disome = paste0(study, "_disome"), ssu = paste0(study, "_SSU"))
  cand[cand %in% available]
}

#' One transcript per gene: the canonical isoform when listed, else the highest-count one
#' @param ids character, transcript ids of the count tables
#' @param totals numeric, total counts per transcript (all libraries of the study)
#' @param tx2gene data.frame with ensembl_tx_name, ensembl_gene_id, external_gene_name
#' @param canonical character or NULL, canonical transcript ids
#' @return data.table(id, gene_id, gene) of the kept transcripts
#' @keywords internal
differential_gene_rows <- function(ids, totals, tx2gene, canonical = NULL) {
  i <- match(ids, tx2gene$ensembl_tx_name)
  d <- data.table::data.table(id = ids, total = totals, gene_id = tx2gene$ensembl_gene_id[i],
                              gene = tx2gene$external_gene_name[i])
  d[is.na(gene_id), gene_id := id]
  d[is.na(gene) | gene == "", gene := gene_id]
  d[, canon := id %in% canonical]
  d <- d[order(gene_id, -canon, -total, id)]
  d[!duplicated(gene_id), .(id, gene_id, gene)]
}

#' Load everything a study needs: experiments, raw count matrices, design
#'
#' @param study character, study name
#' @param exp_dir character or NULL, ORFik experiment directory (NULL = ORFik default)
#' @param available character, existing experiment names (NULL = list them)
#' @param metadata_sources see differential_metadata(); NULL = design from the experiment columns
#' @return list(study, samples, counts (modality -> integer matrix genes x Runs, one transcript per
#'  gene), genes (id, gene_id, gene), inputs (files for the staleness check), design_source)
#' @keywords internal
differential_study_inputs <- function(study, exp_dir = NULL, available = NULL,
                                      metadata_sources = getOption("RiboCrypt.differential_metadata")) {
  read_exp <- function(name) {
    args <- list(name, validate = FALSE, output.env = new.env())
    if (!is.null(exp_dir)) args$in.dir <- exp_dir
    suppressMessages(do.call(ORFik::read.experiment, args))
  }
  if (is.null(available)) {
    dir <- if (is.null(exp_dir)) ORFik::config()["exp"] else exp_dir
    available <- sub("\\.csv$", "", list.files(dir, "\\.csv$"))
  }
  exps <- differential_study_experiments(study, available)
  if (!length(exps)) stop("No experiment found for study ", study)
  regions <- differential_count_regions()
  counts <- list(); samples <- list(); inputs <- character(); ref_dir <- NULL
  for (m in names(exps)) {
    df <- read_exp(exps[[m]])
    if (is.null(ref_dir)) ref_dir <- dirname(df@txdb)
    if (!"Run" %in% colnames(df)) next
    path <- file.path(ORFik::QCfolder(df), paste0("countTable_", regions[[m]], c(".qs", ".rds")))
    path <- path[file.exists(path)][1]
    if (is.na(path)) next
    se <- suppressMessages(ORFik::countTable(df, regions[[m]], type = "summarized"))
    mat <- SummarizedExperiment::assay(se)
    if (ncol(mat) != nrow(df) || !identical(colnames(mat), ORFik::bamVarName(df))) {
      warning("Count table of ", exps[[m]], " does not match the experiment rows: modality left out", call. = FALSE)
      next
    }
    colnames(mat) <- as.character(df$Run)
    design <- differential_samples_from_experiment(df)
    keep <- design$modality == m & !duplicated(design$Run)
    design <- design[keep]
    if (!nrow(design)) next
    counts[[m]] <- mat[, design$Run, drop = FALSE]
    samples[[m]] <- design
    inputs <- c(inputs, path)
  }
  if (!length(counts)) stop("No count table found for study ", study)
  samples <- data.table::rbindlist(samples)
  design_source <- "experiment"
  meta <- differential_metadata(samples$Run, metadata_sources)
  if (!is.null(meta) && nrow(meta)) {
    meta[, modality := differential_modality_of(LIBRARYTYPE)]
    meta <- differential_samples(meta)
    samples <- merge(samples[, .(Run, modality)], meta, by = c("Run", "modality"))
    design_source <- "metadata"
    inputs <- c(inputs, metadata_sources[file.exists(path.expand(as.character(metadata_sources)))])
  }
  for (m in names(counts)) {
    runs <- intersect(colnames(counts[[m]]), samples[modality == m, Run])
    counts[[m]] <- if (length(runs)) counts[[m]][, runs, drop = FALSE]
  }
  counts <- counts[!vapply(counts, is.null, logical(1))]
  if (!length(counts)) stop("No library of study ", study, " is in the metadata (KEEP = TRUE)")
  ids <- Reduce(intersect, lapply(counts, rownames))
  totals <- Reduce(`+`, lapply(counts, function(m) rowSums(m[ids, , drop = FALSE])))
  sym_file <- file.path(ref_dir, "gene_symbol_tx_table.fst")
  tx2gene <- if (file.exists(sym_file)) differential_cached_read(sym_file, function(p) fst::read_fst(p, as.data.table = TRUE)) else
    data.table::data.table(ensembl_tx_name = character(), ensembl_gene_id = character(), external_gene_name = character())
  can_file <- file.path(ref_dir, "canonical_isoforms.txt")
  canonical <- if (file.exists(can_file)) differential_cached_read(can_file, function(p) readLines(p, warn = FALSE))
  genes <- differential_gene_rows(ids, totals, tx2gene, canonical)
  counts <- lapply(counts, function(m) m[genes$id, , drop = FALSE])
  list(study = study, samples = samples, counts = counts, genes = genes, inputs = unique(inputs),
       design_source = design_source, experiments = exps)
}

#' Parameters that decide the content of the differential products (stored in the manifest)
#' @keywords internal
differential_params <- function(alpha = 0.05, max_contrasts = 40L, min_count = 10L) {
  list(alpha = alpha, max_contrasts = as.integer(max_contrasts), min_count = as.integer(min_count),
       regions = differential_count_regions(), ratios = names(differential_ratios()),
       method = differential_method(), isoform = "canonical_isoforms.txt, else highest count", shrink = "ashr (modalities only)",
       ratio_fit = "local", size_factors = "median of ratios per modality")
}

#' Differential expression of one study: every design contrast, every modality and ratio
#'
#' @param samples data.frame for differential_samples()
#' @param counts named list, modality -> integer matrix genes x Runs (raw counts, one row per gene)
#' @param genes data.frame(id, gene) or NULL
#' @param study character
#' @param alpha numeric FDR level (independent filtering, n_sig, regulation classes)
#' @param max_contrasts integer
#' @param min_count integer, expression filter
#' @param progress function(fraction, message) or NULL
#' @return list(index, results, qc) in the layout of the products
#' @keywords internal
differential_study_compute <- function(samples, counts, genes = NULL, study = "", alpha = 0.05, max_contrasts = 40L,
                                       min_count = 10L, progress = NULL) {
  tick <- function(f, msg) if (is.function(progress)) progress(f, msg)
  samples <- differential_samples(samples)
  samples <- samples[vapply(seq_len(nrow(samples)), function(i) Run[i] %in% colnames(counts[[modality[i]]]), logical(1))]
  des <- differential_contrasts(samples, max_contrasts)
  arms <- des$arms; contrasts <- des$contrasts
  s <- des$samples
  labels <- differential_modalities()
  res <- list(); idx <- list(); fits <- list(); sf <- list(); notes <- character()
  put <- function(cid, measure, kind, tab, n_cmp, n_ref, tested, fit = NULL, shrink = "none", stat_scale = NA_real_, note = "") {
    tab <- tab[!is.na(lfc)]
    res[[length(res) + 1L]] <<- cbind(contrast_id = cid, measure = measure, tab)
    idx[[length(idx) + 1L]] <<- data.table::data.table(
      contrast_id = cid, measure = measure, kind = kind, n_cmp = as.integer(n_cmp), n_ref = as.integer(n_ref),
      tested = tested, n_genes = nrow(tab), n_sig = if (tested) sum(tab$padj < alpha, na.rm = TRUE) else NA_integer_,
      design = if (is.null(fit)) "none (no replicates: effect sizes only, no p-values)" else fit$design,
      batch = if (is.null(fit)) FALSE else fit$batch, fit_type = if (is.null(fit)) "none" else paste0(fit$method, ":", fit$fit_type),
      shrink = shrink, stat_scale = stat_scale, note = note)
  }
  mods <- intersect(names(labels), unique(arms$modality))
  step <- 0; steps <- length(mods) + length(differential_ratios()) + 1
  for (m in mods) {
    step <- step + 1; tick(step / steps, paste(labels[[m]], "model"))
    am <- arms[modality == m]
    cell_of <- unique(am[, .(Run, cell)])
    cm <- counts[[m]][, cell_of$Run, drop = FALSE]
    sf[[m]] <- differential_size_factors(cm)
    batch <- s$BATCH[match(paste(cell_of$Run, m), paste(s$Run, s$modality))]
    fits[[m]] <- tryCatch(differential_fit(cm, cell_of$cell, batch, sf[[m]], min_count = min_count),
                          error = function(e) { notes <<- c(notes, paste0(m, ": ", conditionMessage(e))); NULL })
    for (cid in unique(am$contrast_id)) {
      a <- am[contrast_id == cid]
      cmp <- a[arm == "cmp"]; ref <- a[arm == "ref"]
      if (!nrow(cmp) || !nrow(ref)) next
      fit <- fits[[m]]
      can_test <- !is.null(fit) && all(c(cmp$cell[1], ref$cell[1]) %in% names(fit$groups))
      if (can_test) {
        w <- stats::setNames(c(1, -1), c(cmp$cell[1], ref$cell[1]))
        tab <- differential_test(fit, w, alpha)
        put(cid, m, "modality", tab, nrow(cmp), nrow(ref), TRUE, fit, differential_shrink_type(), differential_stat_scale(tab$stat))
      } else {
        tab <- differential_effect_only(cm, cmp$Run, ref$Run, sf[[m]], min_count)
        put(cid, m, "modality", tab, nrow(cmp), nrow(ref), FALSE,
            note = if (min(nrow(cmp), nrow(ref)) < 2L) "no replicates" else "model not estimable")
      }
    }
  }
  for (r in names(differential_ratios())) {
    step <- step + 1
    def <- differential_ratios()[[r]]
    if (!all(c(def$num, def$den) %in% mods)) next
    tick(step / steps, paste(def$label, "model"))
    both <- intersect(arms[modality == def$num, contrast_id], arms[modality == def$den, contrast_id])
    if (!length(both)) next
    an <- arms[modality == def$num & contrast_id %in% both]; ad <- arms[modality == def$den & contrast_id %in% both]
    cn <- unique(an[, .(Run, cell)]); cd <- unique(ad[, .(Run, cell)])
    fit <- tryCatch(differential_fit_ratio(counts[[def$num]][, cn$Run, drop = FALSE], counts[[def$den]][, cd$Run, drop = FALSE],
                                           cn$cell, cd$cell, sf[[def$num]][cn$Run], sf[[def$den]][cd$Run], min_count = min_count),
                    error = function(e) { notes <<- c(notes, paste0(r, ": ", conditionMessage(e))); NULL })
    fits[[r]] <- fit
    for (cid in both) {
      cells <- c(paste0("num\r", an[contrast_id == cid & arm == "cmp", cell][1]), paste0("num\r", an[contrast_id == cid & arm == "ref", cell][1]),
                 paste0("den\r", ad[contrast_id == cid & arm == "cmp", cell][1]), paste0("den\r", ad[contrast_id == cid & arm == "ref", cell][1]))
      n_cmp <- min(an[contrast_id == cid & arm == "cmp", .N], ad[contrast_id == cid & arm == "cmp", .N])
      n_ref <- min(an[contrast_id == cid & arm == "ref", .N], ad[contrast_id == cid & arm == "ref", .N])
      if (!is.null(fit) && all(cells %in% names(fit$groups))) {
        tab <- differential_test(fit, stats::setNames(c(1, -1, -1, 1), cells), alpha, shrink = FALSE)
        tab[, mean := NA_real_]
        put(cid, r, "ratio", tab, n_cmp, n_ref, TRUE, fit, "none (interaction)", differential_stat_scale(tab$stat))
      } else {
        get <- function(m) { for (x in res) if (isTRUE(x$contrast_id[1] == cid && x$measure[1] == m)) return(x); NULL }
        num <- get(def$num); den <- get(def$den)
        if (is.null(num) || is.null(den)) next
        j <- merge(num[, .(id, a = lfc)], den[, .(id, b = lfc)], by = "id")
        put(cid, r, "ratio", differential_result_table(j$id, lfc = j$a - j$b), n_cmp, n_ref, FALSE, note = "no replicates")
      }
    }
  }
  tick(1, "Tables")
  empty_results <- data.table::data.table(contrast_id = character(), measure = character(), id = character(), gene = character(),
                                          mean = numeric(), lfc = numeric(), se = numeric(), shrunk = numeric(), stat = numeric(),
                                          pvalue = numeric(), padj = numeric(), class = character())
  if (length(res)) {
    results <- data.table::rbindlist(res)
    results[, gene := if (is.null(genes)) id else { g <- genes$gene[match(id, genes$id)]; ifelse(is.na(g), id, g) }]
    results[, class := NA_character_]
    order_m <- names(differential_measure_labels())
    results <- results[order(match(contrast_id, contrasts$contrast_id), match(measure, order_m))]
    # Regulation classes where RNA, Ribo and TE are all tested
    index <- data.table::rbindlist(idx)
    te_ok <- index[, .(ok = all(c("rna", "ribo", "te") %in% measure[tested])), by = contrast_id][ok == TRUE, contrast_id]
    for (cid in te_ok) {
      w <- data.table::dcast(results[contrast_id == cid & measure %in% c("rna", "ribo", "te")], id ~ measure, value.var = c("lfc", "padj"))
      w[, class := differential_regulation(padj_rna, padj_ribo, padj_te, lfc_rna, lfc_te, alpha)]
      results[contrast_id == cid & measure == "te", class := w$class[match(id, w$id)]]
    }
    results[, row := .I]
    rows <- results[, .(row_from = min(row), row_to = max(row)), by = .(contrast_id, measure)]
    results[, row := NULL]
    index <- merge(index, rows, by = c("contrast_id", "measure"), sort = FALSE)
    index <- merge(index, contrasts[, .(contrast_id, label, factor, cmp, ref, stratum, cnote = note)], by = "contrast_id", sort = FALSE)
    index[, note := trimws(paste(note, cnote, sep = ifelse(nzchar(note) & nzchar(cnote), "; ", "")))][, cnote := NULL]
    index[, study := study]
    index <- index[order(row_from)]
    data.table::setcolorder(results, names(empty_results))
    index <- index[, .(study, contrast_id, measure, kind, label, factor, cmp, ref, stratum, n_cmp, n_ref, tested, n_genes, n_sig,
                       row_from, row_to, design, batch, fit_type, shrink, stat_scale, note)]
  } else {
    results <- empty_results
    index <- data.table::data.table(study = character(), contrast_id = character(), measure = character(), kind = character(),
      label = character(), factor = character(), cmp = character(), ref = character(), stratum = character(), n_cmp = integer(),
      n_ref = integer(), tested = logical(), n_genes = integer(), n_sig = integer(), row_from = integer(), row_to = integer(),
      design = character(), batch = logical(), fit_type = character(), shrink = character(), stat_scale = numeric(), note = character())
  }
  # Sanity outputs
  qs <- list(); cors <- list(); pvar <- list(); disp <- list()
  for (m in mods) {
    runs <- unique(arms[modality == m, Run])
    cm <- counts[[m]][, runs, drop = FALSE]
    q <- differential_sample_qc(cm, sf[[m]])
    sm <- s[modality == m][match(runs, Run)]
    qs[[m]] <- data.table::data.table(Run = runs, modality = m, cell = differential_cell_label(sm$cell), batch = sm$BATCH,
                                      replicate = sm$REPLICATE, counts = as.numeric(colSums(cm)), size_factor = unname(sf[[m]][runs]),
                                      genes_detected = as.integer(colSums(cm >= min_count)),
                                      in_model = if (is.null(fits[[m]])) FALSE else runs %in% fits[[m]]$runs,
                                      PC1 = q$pca$PC1, PC2 = q$pca$PC2)
    cors[[m]] <- q$cor; pvar[[m]] <- q$var
  }
  for (f in names(fits)) if (!is.null(fits[[f]])) disp[[f]] <- differential_dispersion_summary(fits[[f]])
  qc <- list(samples = as.data.frame(data.table::rbindlist(qs)), dispersion = disp, cor = cors, pca_var = pvar,
             params = c(differential_params(alpha, max_contrasts, min_count),
                        list(study = study, dropped_contrasts = des$dropped, notes = notes,
                             versions = differential_versions())))
  list(index = index, results = results, qc = qc)
}

#' Versions of the statistical packages behind the active backend
#' @keywords internal
differential_versions <- function() {
  pkgs <- unique(c(switch(differential_method(), deseq2 = , deseq2_gp = "DESeq2", edger = , edger4 = "edgeR", limma = c("limma", "edgeR"),
                          glmgampoi = "glmGamPoi", character()), "DESeq2", if (differential_shrink_type() == "ashr") "ashr"))
  ok <- vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
  c(method = differential_method(), vapply(pkgs[ok], function(p) as.character(utils::packageVersion(p)), character(1)))
}

#' Run a study from its inputs
#' @keywords internal
differential_study_run <- function(inputs, alpha = 0.05, max_contrasts = 40L, progress = NULL) {
  out <- differential_study_compute(inputs$samples, inputs$counts, inputs$genes, inputs$study, alpha, max_contrasts,
                                    progress = progress)
  out$qc$params$design_source <- inputs$design_source
  out$qc$params$experiments <- inputs$experiments
  out
}

#' Size guard of a live computation
#' @param n_libraries integer
#' @param limit integer, options(RiboCrypt.differential_live_max =) (default 80 libraries)
#' @return list(ok, seconds, message)
#' @keywords internal
differential_live_cost <- function(n_libraries, limit = getOption("RiboCrypt.differential_live_max", 80L)) {
  seconds <- round(8 + 1.2 * n_libraries + 0.02 * n_libraries^2)
  ok <- n_libraries <= limit
  list(ok = ok, seconds = seconds,
       message = if (ok) sprintf("Not precomputed: computing live for %d libraries, about %d s.", n_libraries, seconds) else
         sprintf("Not precomputed, and %d libraries exceed the live limit of %d: ask for this study to be precomputed.", n_libraries, limit))
}

#' The differential products of a study through the contract
#'
#' The index is read first; results are read per contrast x measure block. When the products are
#' missing or stale the whole study is computed live once (session cache) under the size guard.
#' @param collection_dir character, collection directory
#' @param study character
#' @param exp_dir,available,metadata_sources see differential_study_inputs()
#' @param progress function(fraction, message) or NULL
#' @return list(index, qc(), results(contrast_id, measures)) with provenance in attribute "rc_product" of index
#' @keywords internal
differential_study_get <- function(collection_dir, study, exp_dir = NULL, available = NULL,
                                   metadata_sources = getOption("RiboCrypt.differential_metadata"), progress = NULL) {
  live <- NULL
  live_all <- function() {
    if (is.null(live)) {
      key <- digest::digest(list("differential_live", study, exp_dir, metadata_sources), algo = "xxhash64")
      store <- rc_product_cache()
      hit <- store$get(key)
      if (cachem::is.key_missing(hit)) {
        inputs <- differential_study_inputs(study, exp_dir, available, metadata_sources)
        cost <- differential_live_cost(sum(vapply(inputs$counts, ncol, integer(1))))
        if (!cost$ok) stop(cost$message)
        hit <- differential_study_run(inputs, progress = progress)
        store$set(key, hit)
      }
      live <<- hit
    }
    live
  }
  # the parameters (thresholds, backend, regions) must be the app's: a product built otherwise is stale
  params <- differential_params()
  index <- rc_product_get("differential_index", collection_dir, study, compute = function() live_all()$index, cache = FALSE, params = params)
  list(index = index,
       qc = function() rc_product_get("differential_qc", collection_dir, study, compute = function() live_all()$qc, cache = FALSE, params = params),
       results = function(contrast, measures) {
         rows <- index[index$contrast_id %in% contrast & index$measure %in% measures]
         data.table::rbindlist(lapply(seq_len(nrow(rows)), function(i) {
           rc_product_get("differential_results", collection_dir, study, compute = function() live_all()$results,
                          rows = c(rows$row_from[i], rows$row_to[i]), cache = FALSE, params = params)
         }))
       })
}

#' Catalog of the precomputed study contrasts of a collection (NULL when not built)
#' @keywords internal
differential_catalog <- function(collection_dir) {
  rc_product_get("differential_catalog", collection_dir)
}

#' Custom contrast between two groups of libraries of one modality (live)
#'
#' DESeq2 on raw counts, design ~ group, or ~ study + group when the groups span several studies
#' (`within_study`: only studies holding both groups are used, and the study is a blocking term).
#' @param counts integer matrix genes x Runs
#' @param tab data.table(Run, group, study)
#' @param ref,cmp character, group names
#' @param within_study logical
#' @param alpha numeric
#' @return list(table = data.table(id, mean, lfc, se, shrunk, stat, pvalue, padj), n_cmp, n_ref, design, tested, note)
#' @keywords internal
differential_custom <- function(counts, tab, ref, cmp, within_study = TRUE, alpha = 0.05) {
  x <- global_pair_table(tab, ref, cmp, within_study)
  x <- x[Run %in% colnames(counts)]
  n_cmp <- sum(x$group == cmp); n_ref <- sum(x$group == ref)
  if (!n_cmp || !n_ref) stop("Both groups need libraries with counts", if (within_study) " in studies holding both groups")
  cm <- counts[, x$Run, drop = FALSE]
  sf <- differential_size_factors(cm)
  if (min(n_cmp, n_ref) < 2L) {
    return(list(table = differential_effect_only(cm, x[group == cmp, Run], x[group == ref, Run], sf), n_cmp = n_cmp, n_ref = n_ref,
                design = "none (no replicates: effect sizes only, no p-values)", tested = FALSE, note = "no replicates"))
  }
  batch <- if (data.table::uniqueN(x$study) > 1L) x$study
  fit <- differential_fit(cm, x$group, batch, sf)
  if (is.null(fit)) stop("The model is not estimable for these groups")
  note <- if (!is.null(batch) && !fit$batch) "study could not be used as a blocking term (confounded with the groups)" else ""
  list(table = differential_test(fit, stats::setNames(c(1, -1), c(cmp, ref)), alpha), n_cmp = n_cmp, n_ref = n_ref,
       design = sub("batch", "study", fit$design), tested = TRUE, note = note, stat_scale = NA_real_)
}
