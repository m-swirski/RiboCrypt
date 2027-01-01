# Library metrics for the "Global / differential" level of app v2: every library of a collection
# reduced to features over all genes (one row per Run). Sources, all stored products:
#  - the QC table (metadata_done_samples_extended_qc.csv): frames, TIS/TTS/PP peak strength, ...
#  - the collection motif tables (meta_collection_tables/meta_collection_table_<anchor>.fst, rows =
#    positions -300..299, one column per Run): log2 pause at Pro-Pro motifs and stop codons relative
#    to flanks = the elongation / termination fingerprint of the paper (Supplementary Fig. 2G)
#  - region totals (QC_STATS/totalCounts_<region>.rds, named by Run): leader:CDS, trailer:CDS
#  - gene-set scores (5'TOP, ISR; Fig. 6) from QC_STATS/countTable_cds.qs: expensive, built offline
#    by inst/scripts/build_library_metrics.R or on demand.

#' Log2 pause score of motif meta-coverage
#'
#' Mean coverage in a window around the anchor relative to the mean of a flank,
#' log2((window + 0.5) / (flank + 0.5)), one value per column (library).
#' @param M numeric matrix, rows = positions, columns = libraries
#' @param pos integer, position of each row relative to the anchor
#' @param win,flank integer(2), inclusive position ranges
#' @param pseudo numeric pseudocount
#' @return named numeric vector
#' @keywords internal
global_pause_score <- function(M, pos, win, flank, pseudo = 0.5) {
  stopifnot(nrow(M) == length(pos))
  p <- colMeans(M[pos >= win[1] & pos <= win[2], , drop = FALSE])
  f <- colMeans(M[pos >= flank[1] & pos <= flank[2], , drop = FALSE])
  log2((p + pseudo) / (f + pseudo))
}

#' Paper fingerprint windows (Supplementary Fig. 2G; scripts 02q_fig2_levels_data.R)
#' @keywords internal
global_pause_windows <- function() {
  list(PP = list(win = c(0, 5), flank = c(90, 300)),
       TTS = list(win = c(-8, -2), flank = c(-150, -60)))
}

#' Pausing fingerprint per library from the collection motif tables
#' @param collection_dir character, all_samples-<Organism> folder
#' @return data.table(Run, pause_PP, pause_TTS, motif_depth) or NULL when the tables are missing
#' @keywords internal
global_motif_metrics <- function(collection_dir) {
  files <- file.path(collection_dir, "meta_collection_tables",
                     paste0("meta_collection_table_", names(global_pause_windows()), ".fst"))
  if (!all(file.exists(files))) return(NULL)
  w <- global_pause_windows()
  mats <- lapply(files, function(f) as.matrix(fst::read_fst(f)))
  runs <- Reduce(intersect, lapply(mats, colnames))
  pos <- seq_len(nrow(mats[[1]])) - 1L - nrow(mats[[1]]) %/% 2L
  scores <- Map(function(M, x) global_pause_score(M[, runs, drop = FALSE], pos, x$win, x$flank), mats, w)
  data.table::data.table(Run = runs, pause_PP = unname(scores[[1]]), pause_TTS = unname(scores[[2]]),
                         motif_depth = unname(colSums(mats[[1]][, runs, drop = FALSE])))
}

#' Region ratios per library from the stored region totals
#'
#' Totals are looked up by Run id only, never by position. Files without usable Run ids (no names,
#' library labels, duplicated ids) give a warning and no region metrics; a Run that is missing
#' from a file gives a warning that names it and NA for that Run.
#' @param collection_dir character
#' @param runs character, Run ids of the collection
#' @return data.table(Run, cds_reads, log2_leader_cds, log2_trailer_cds) or NULL
#' @keywords internal
global_region_metrics <- function(collection_dir, runs) {
  f <- file.path(collection_dir, "QC_STATS", paste0("totalCounts_", c("cds", "leaders", "trailers"), ".rds"))
  if (!all(file.exists(f))) return(NULL)
  tot <- tryCatch(lapply(f, global_totals_by_run, runs = runs), error = function(e) {
    warning("Leader:CDS and trailer:CDS are left out: ", conditionMessage(e), call. = FALSE)
    NULL
  })
  if (is.null(tot)) return(NULL)
  ratio <- function(a, b) log2((a + 1) / (b + 1))
  data.table::data.table(Run = runs, cds_reads = unname(tot[[1]]),
                         log2_leader_cds = unname(ratio(tot[[2]], tot[[1]])),
                         log2_trailer_cds = unname(ratio(tot[[3]], tot[[1]])))
}

#' Region totals of the given Runs, looked up by Run id
#' @param file rds of a numeric vector named by Run
#' @param runs character, Run ids
#' @return unnamed numeric, one value per `runs` (NA, with a warning, for a Run that is not in the file)
#' @keywords internal
global_totals_by_run <- function(file, runs) {
  x <- readRDS(file)
  ids <- names(x)
  first <- function(v) paste0(paste(utils::head(v, 5), collapse = ", "), if (length(v) > 5) ", ...")
  if (!is.numeric(x) || is.null(ids)) stop(basename(file), " has no Run ids", call. = FALSE)
  dup <- unique(c(ids[duplicated(ids)], runs[duplicated(runs)]))
  if (length(dup)) stop(basename(file), ": duplicated ids: ", first(dup), call. = FALSE)
  missing <- runs[!runs %in% ids]
  if (length(missing) == length(runs)) stop(basename(file), " holds none of the Runs of the collection", call. = FALSE)
  if (length(missing)) warning(basename(file), ": no total for ", length(missing), " of ", length(runs),
                               " Runs (set to NA): ", first(missing), call. = FALSE)
  as.numeric(x[match(runs, ids)])
}

#' QC table columns used as library metrics (renamed to syntactic names)
#' @keywords internal
global_qc_metric_columns <- function() {
  c(frame0 = "Frame_usage_0", frame1 = "Frame_usage_1", frame2 = "Frame_usage_2",
    tis_peak = "tis_peak_strength", tts_peak = "tts_peak_strength", pp_peak = "pp_peak_strength",
    drop_in = "drop_in", drop_off = "drop_off", cds_vs_15nt = "cds_strength_vs_15ntpluss",
    leader_pct = "Leader_Pct_mRNA", cds_pct = "CDS_Pct_mRNA", trailer_pct = "Trailer_Pct_mRNA",
    unique_pct = "Uniquely mapped reads %", rRNA_pct = "rRNA_Pct", protein_coding_pct = "ProteinCoding_Pct",
    read_length_mode = "Read_Length_Mode", active_genes = "Active_PC_Genes_min10")
}

#' Library metrics from a QC / metadata table
#' @param qc data.frame with a Run column and any of global_qc_metric_columns()
#' @param runs character, Runs to keep
#' @return data.table(Run, <metrics>) or NULL when no metric column exists
#' @keywords internal
global_qc_metrics <- function(qc, runs) {
  if (is.null(qc) || !"Run" %in% names(qc)) return(NULL)
  cols <- global_qc_metric_columns()
  cols <- cols[cols %in% names(qc)]
  if (!length(cols)) return(NULL)
  qc <- data.table::as.data.table(qc)[Run %in% runs & !duplicated(Run)]
  out <- qc[, c("Run", unname(cols)), with = FALSE]
  data.table::setnames(out, c("Run", names(cols)))
  for (j in names(cols)) data.table::set(out, j = j, value = suppressWarnings(as.numeric(out[[j]])))
  out
}

#' Predefined gene sets (paper Fig. 6): 5'TOP mRNAs and ISR markers
#' @return named list of functions(symbols) -> logical
#' @keywords internal
global_gene_sets <- function() {
  top_extra <- c("EEF1A1", "EEF1B2", "EEF1D", "EEF1G", "EEF2", "TPT1", "PABPC1", "NACA", "BTF3", "EIF3E",
                 "EIF3F", "EIF3H", "EIF4B", "HNRNPA1", "NPM1", "UBA52", "FAU", "RACK1", "VIM")
  isr <- c("ATF4", "ATF5", "PPP1R15A", "DDIT3", "SLC35A4", "ASNS", "CHAC1", "TRIB3")
  list(TOP = function(g) grepl("^RP[SL][0-9]+[AXY]?$|^RPLP[0-2]$|^RPSA$", g) | g %in% top_extra,
       ISR = function(g) g %in% isr)
}

#' Collapse a transcript count matrix to one row per gene symbol (highest-count transcript)
#' @param counts numeric matrix, rownames = transcript ids
#' @param symbols data.frame with ensembl_tx_name and external_gene_name (ORFik::symbols)
#' @return matrix with upper-case gene symbols as rownames
#' @keywords internal
global_counts_by_gene <- function(counts, symbols) {
  g <- toupper(symbols$external_gene_name[match(rownames(counts), symbols$ensembl_tx_name)])
  ok <- !is.na(g) & nzchar(g)
  counts <- counts[ok, , drop = FALSE]; g <- g[ok]
  best <- order(g, -rowSums(counts))
  keep <- best[!duplicated(g[best])]
  out <- counts[keep, , drop = FALSE]
  rownames(out) <- g[keep]
  out
}

#' Log2 CPM of a count matrix
#' @param lib_size numeric, library sizes (default: column sums)
#' @keywords internal
global_log_cpm <- function(counts, lib_size = colSums(counts)) {
  log2(sweep(counts, 2L, pmax(lib_size, 1) / 1e6, "/") + 1)
}

#' Gene-set scores per library: mean log2 CPM of the set, optionally centred within study
#' @param gene_counts matrix, rownames = gene symbols, columns = Runs
#' @param study character, study of each column (NULL: no centring)
#' @param sets named list of functions, see global_gene_sets()
#' @param lib_size numeric, library sizes (default: column sums of gene_counts)
#' @return data.table(Run, score_<set>...)
#' @keywords internal
global_geneset_scores <- function(gene_counts, study = NULL, sets = global_gene_sets(),
                                  lib_size = colSums(gene_counts)) {
  lc <- global_log_cpm(gene_counts, lib_size)
  out <- data.table::data.table(Run = colnames(gene_counts))
  for (s in names(sets)) {
    rows <- sets[[s]](rownames(lc))
    v <- if (any(rows)) colMeans(lc[rows, , drop = FALSE]) else rep(NA_real_, ncol(lc))
    if (!is.null(study)) v <- v - stats::ave(v, study)
    data.table::set(out, j = paste0("score_", s), value = unname(v))
  }
  out
}

#' Merge metric tables by Run (outer join on `runs`)
#' @keywords internal
global_merge_metrics <- function(runs, parts) {
  out <- data.table::data.table(Run = runs)
  for (p in parts[!vapply(parts, is.null, logical(1))]) {
    p <- p[!duplicated(Run)]
    out <- merge(out, p, by = "Run", all.x = TRUE, sort = FALSE)
  }
  out[match(runs, Run)]
}

#' Library metrics of one collection
#' @param df ORFik experiment of an all_samples-<Organism> collection
#' @param qc QC / metadata table (Run + QC columns) or NULL
#' @param gene_sets logical, also compute TOP / ISR scores from countTable_cds (slow: ~2.5 GB)
#' @return data.table, one row per Run
#' @keywords internal
global_library_metrics <- function(df, qc = NULL, gene_sets = FALSE) {
  dir <- ORFik::resFolder(df)
  runs <- as.character(df$Run)
  parts <- list(global_qc_metrics(qc, runs), global_motif_metrics(dir), global_region_metrics(dir, runs))
  if (gene_sets) parts <- c(parts, list(global_geneset_metrics(df, qc)))
  global_merge_metrics(runs, parts)
}

#' TOP / ISR scores of a collection from the stored CDS count table (CPM over all CDS counts; study-centred when known)
#' @keywords internal
global_geneset_metrics <- function(df, qc = NULL) {
  counts <- global_collection_counts(df)
  sym <- ORFik::symbols(df)
  g <- toupper(sym$external_gene_name[match(rownames(counts), sym$ensembl_tx_name)])
  sets <- global_gene_sets()
  in_set <- Reduce(`|`, lapply(sets, function(f) f(g)))
  gc <- global_counts_by_gene(counts[which(in_set), , drop = FALSE], sym)
  study <- if (!is.null(qc) && all(c("Run", "BioProject") %in% names(qc))) {
    as.character(qc$BioProject[match(colnames(gc), qc$Run)])
  }
  if (!is.null(study)) study[is.na(study)] <- "unknown"
  global_geneset_scores(gc, study, sets, lib_size = colSums(counts))
}


#' CDS count matrix of a collection, columns = Run ids, cached per process (file + mtime)
#' @keywords internal
global_collection_counts <- function(df, region = "cds") {
  f <- file.path(ORFik::resFolder(df), "QC_STATS", paste0("countTable_", region, ".qs"))
  key <- paste(normalizePath(f, mustWork = FALSE), file.mtime(f))
  rc_mem_cached("global_counts", key, function() {
    rc_mem_clear("global_counts") # free the previous collection's matrix before loading
    se <- suppressMessages(ORFik::countTable(df, region, type = "summarized"))
    m <- SummarizedExperiment::assay(se)
    colnames(m) <- gene_by_library_table_runs(se, basename(f))  # stops on missing or duplicated Runs
    m
  }, max_n = 1L)
}

#' Location of a prebuilt library metrics table
#'
#' options(RiboCrypt.library_metrics =) is a file, a directory holding
#' library_metrics_<collection>.fst, or a named vector by collection name.
#' @return path or NULL
#' @keywords internal
global_metrics_path <- function(collection_name, option = getOption("RiboCrypt.library_metrics"),
                                collection_dir = NULL) {
  rc_collection_product_path(collection_dir, paste0("library_metrics_", collection_name, ".fst"), option,
                             collection_name)
}

#' Library metrics for the app: prebuilt table if configured, else the cheap metrics on the fly
#' @keywords internal
global_metrics_load <- function(df, qc = NULL) {
  p <- global_metrics_path(ORFik::name(df), collection_dir = rc_collection_dir(df))
  if (!is.null(p)) {
    m <- fst::read_fst(p, as.data.table = TRUE)
    return(m[Run %in% as.character(df$Run)])
  }
  global_library_metrics(df, qc, gene_sets = FALSE)
}

#' Join extra per-library metrics (data.table with a Run column and numeric columns) by Run
#' @param metrics data.table(Run, ...)
#' @param extra data.table(Run, ...) or NULL; non-numeric columns other than Run are dropped
#' @keywords internal
global_metrics_join <- function(metrics, extra = NULL) {
  if (is.null(extra) || !nrow(extra) || !"Run" %in% names(extra)) return(metrics)
  extra <- data.table::as.data.table(extra)
  keep <- c("Run", setdiff(names(extra)[vapply(extra, is.numeric, logical(1))], names(metrics)))
  if (length(keep) < 2L) return(metrics)
  merge(metrics, unique(extra[, ..keep], by = "Run"), by = "Run", all.x = TRUE, sort = FALSE)
}

#' Human-readable metric labels
#' @keywords internal
global_metric_labels <- function(metrics) {
  # Labels carry the unit and the normalisation (statistics review 2026-12-01): cds_reads is the
  # isoform-summed P-site total of totalCounts_cds.rds (a read counts once per isoform, 4.6x the
  # gene-level total in human), and the gene-set scores are study-centred when the study is known.
  known <- c(pause_PP = "Pro-Pro pause (log2 vs flank)", pause_TTS = "Stop-codon pause (log2 vs flank)",
             motif_depth = "Pro-Pro table P-sites (depth)", cds_reads = "CDS P-sites (summed over isoforms)",
             log2_leader_cds = "Leader : CDS (log2)", log2_trailer_cds = "Trailer : CDS (log2)",
             # massiveNGSpipe library_geneset_scores v2 (2026-12-16): deprecated aliases of the pathway scores, one release
             score_TOP = "5'TOP score (deprecated: ribosomal proteins vs matched background - study median)",
             score_ISR = "ISR score (deprecated: ISR targets vs matched background - study median)",
             frame0 = "Frame 0 usage", frame1 = "Frame +1 usage", frame2 = "Frame +2 usage",
             tis_peak = "TIS peak strength", tts_peak = "TTS peak strength", pp_peak = "PP peak strength",
             drop_in = "Drop-in (TIS)", drop_off = "Drop-off (TTS)", cds_vs_15nt = "CDS vs TIS+15 nt",
             leader_pct = "Leader % of mRNA", cds_pct = "CDS % of mRNA", trailer_pct = "Trailer % of mRNA",
             unique_pct = "Uniquely mapped %", rRNA_pct = "rRNA %", protein_coding_pct = "Protein coding %",
             read_length_mode = "Read length mode", active_genes = "Active genes (>= 10 reads)")
  lab <- known[metrics]
  lab[is.na(lab)] <- metrics[is.na(lab)]
  stats::setNames(metrics, unname(lab))
}

#' Numeric metric columns of a metrics table
#' @keywords internal
global_metric_names <- function(metrics) {
  names(metrics)[vapply(metrics, is.numeric, logical(1)) & names(metrics) != "Run"]
}

#' Group of each Run from an rc_subset (NULL subset = one group "All")
#' @return data.table(Run, group) restricted to `runs`, group as factor in subset order
#' @keywords internal
global_groups <- function(subset, runs) {
  if (is.null(subset)) return(data.table::data.table(Run = runs, group = factor("All")))
  tab <- rc_subset_table(subset)[Run %in% runs]
  tab[, group := factor(group, levels = rc_subset_group_names(subset))]  # the selection's display order
  tab
}

#' Metrics joined with subset group and study, restricted to the subset's libraries
#' @param metrics data.table(Run, <metrics>)
#' @param groups data.table(Run, group), see global_groups()
#' @param metadata data.frame with Run and `study_col`
#' @return data.table(Run, group, study, <metrics>)
#' @keywords internal
global_values <- function(metrics, groups, metadata, study_col = "BioProject") {
  out <- merge(groups, metrics, by = "Run", sort = FALSE)
  study <- if (!is.null(metadata) && all(c("Run", study_col) %in% names(metadata))) {
    as.character(metadata[[study_col]][match(out$Run, metadata$Run)])
  } else rep(NA_character_, nrow(out))
  study[is.na(study) | !nzchar(study)] <- "unknown"
  out[, study := study]
  data.table::setcolorder(out, c("Run", "group", "study"))
  out
}

#' Colour factor per library: the subset group or a metadata column (rare levels -> "Other")
#' @keywords internal
global_colour_factor <- function(values, metadata, column = "group", max_levels = 12L) {
  v <- if (column == "group") as.character(values$group) else {
    as.character(metadata[[column]][match(values$Run, metadata$Run)])
  }
  v[is.na(v) | !nzchar(v)] <- "NA"
  top <- names(sort(table(v), decreasing = TRUE))
  if (length(top) > max_levels) {
    v[!v %in% top[seq_len(max_levels - 1L)]] <- "Other"
    top <- c(top[seq_len(max_levels - 1L)], "Other")
  }
  lev <- if (column == "group" && is.factor(values$group)) intersect(levels(values$group), top) else top
  factor(v, levels = unique(c(lev, top)))
}

#' Qualitative palette (Okabe-Ito first; "Other" / "NA" grey)
#' @param colours named colours of the selection groups (rc_subset_group_colours()) or NULL: levels that
#' are selection groups take the Select page's colour
#' @keywords internal
global_palette <- function(levels, colours = NULL) {
  base <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#000000",
            "#882255", "#44AA99", "#999933", "#AA4499")
  pal <- rep_len(base, length(levels))
  pal[levels %in% c("Other", "NA")] <- "#BBBBBB"
  if (identical(levels, "All")) pal <- "#4D4D4D"
  rc_group_colours_for(levels, colours, function(g) stats::setNames(pal, g))
}

#' QC table for the library metrics: the app metadata if it carries QC columns, else the library QC
#' csv given by options(RiboCrypt.library_qc =) (read once per process by qc_library_table(), the one
#' reader of that file), else NULL
#' @keywords internal
global_qc_table <- function(metadata, option = getOption("RiboCrypt.library_qc")) {
  if (!is.null(metadata) && any(global_qc_metric_columns() %in% names(metadata))) return(metadata)
  qc_library_table(option)
}

#' Cache key of the library metrics of a collection (inputs and their modification times)
#' @keywords internal
global_metrics_key <- function(df, qc = NULL) {
  dir <- ORFik::resFolder(df)
  files <- c(global_metrics_path(ORFik::name(df), collection_dir = dir),
             file.path(dir, "meta_collection_tables", paste0("meta_collection_table_", names(global_pause_windows()), ".fst")),
             file.path(dir, "QC_STATS", paste0("totalCounts_", c("cds", "leaders", "trailers"), ".rds")))
  list(ORFik::name(df), nrow(df), files, as.character(file.mtime(files)), dim(qc), names(qc))
}
