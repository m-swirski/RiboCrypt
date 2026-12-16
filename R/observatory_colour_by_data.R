# Extra colourings of the Select-page UMAP (app v2 phase 3, features spec 10): a gene, a library metric,
# the QC grade, and the meaning of the UMAP axes.
#
# The canvas renderer (inst/js/umap_canvas.js) holds the UMAP; a colouring is ONE small vector in payload
# order: 8-bit values (0..254 between the colour limits, 255 = no value), sent base64 encoded in a custom
# message (about 7 KB for 5,400 libraries) and turned into a typed array by inst/js/umap_colour_extra.js,
# which recolours on the client. Nothing here draws.

#' Column ids of the extra colourings (prefix "x:" keeps them apart from the payload columns)
#' @keywords internal
rc_umap_extra_id <- function(kind, name = NULL) {
  kind <- match.arg(kind, c("gene", "metric", "grade"))
  if (kind == "metric") paste0("x:metric:", name) else paste0("x:", kind)
}

#' Quantise values to 0..254 between two limits (255 = missing)
#' @param values numeric
#' @param lo,hi numeric(1) colour limits; values outside are clamped
#' @return integer
#' @keywords internal
rc_umap_extra_quantise <- function(values, lo, hi) {
  v <- suppressWarnings(as.numeric(values))
  ok <- is.finite(v)
  if (!is.finite(lo) || !is.finite(hi) || hi <= lo) stop("Colour limits must be finite and increasing")
  q <- round(254 * (pmin(pmax(v, lo), hi) - lo) / (hi - lo))
  q[!ok] <- 255
  as.integer(q)
}

#' Bytes (0..255) as base64 text
#' @keywords internal
rc_umap_extra_bytes <- function(q) {
  q <- as.integer(q)
  if (anyNA(q) || any(q < 0L | q > 255L)) stop("Values must be 0..255")
  jsonlite::base64_enc(as.raw(q))
}

#' Gene colouring: log10(CPM + 1) of the CDS, in payload order
#'
#' Limits: 0 (no P-site) to the highest library, no clipping: the log scale already compresses the range and a
#' percentile limit would hide a gene that is expressed in few libraries.
#' @param dt data.table from gene_by_library_read() (Run, cpm; attributes "gene", "rc_product")
#' @param runs character, Runs in payload order
#' @return list (column message of the renderer) or NULL when no library of the UMAP has a value
#' @keywords internal
rc_umap_gene_column <- function(dt, runs) {
  if (is.null(dt) || !nrow(dt)) return(NULL)
  cpm <- as.numeric(dt$cpm)[match(as.character(runs), as.character(dt$Run))]
  cpm[!is.finite(cpm) | cpm < 0] <- NA_real_
  ok <- !is.na(cpm)
  if (!any(ok)) return(NULL)
  v <- log10(cpm + 1)
  hi <- max(v[ok]); if (hi <= 0) hi <- 1
  gene <- attr(dt, "gene"); info <- attr(dt, "rc_product")
  symbol <- as.character(gene$symbol %||% NA)[1]
  if (is.na(symbol) || !nzchar(symbol)) symbol <- as.character(gene$gene_id %||% "gene")[1]
  tx <- as.character(gene$tx_name %||% NA)[1]
  note <- sprintf("log10(CPM + 1). CPM = P-sites in the CDS%s per million P-sites on mRNA of the library. Scale: 0 to the highest library (CPM %s). %s of %s libraries have at least 1 CPM.%s",
    if (!is.na(tx) && nzchar(tx)) paste0(" of ", tx) else "", format(signif(max(cpm[ok]), 3), big.mark = ",", scientific = FALSE),
    format(sum(cpm[ok] >= 1), big.mark = ","), format(sum(ok), big.mark = ","),
    if (identical(info$source, "live")) " Counted live from the collection count table (no precomputed product)." else "")
  list(id = rc_umap_extra_id("gene"), label = paste(symbol, "expression"), type = "num", unit = "log10(CPM + 1)",
       scale = "linear", lo = 0, hi = signif(hi, 4), min = 0, max = signif(hi, 4), back = "log10p1",
       note = note, n = length(runs), n_missing = sum(!ok), symbol = symbol, gene_id = as.character(gene$gene_id %||% NA)[1],
       source = as.character(info$source %||% "precomputed")[1],
       b64 = rc_umap_extra_bytes(rc_umap_extra_quantise(v, 0, hi)))
}

#' Units of the library metrics (legend); labels come from global_metric_labels()
#' @keywords internal
rc_umap_metric_units <- function() {
  c(frame0 = "% of CDS P-sites", frame1 = "% of CDS P-sites", frame2 = "% of CDS P-sites",
    score_TOP = "log2 CPM vs expression-matched background, study median subtracted",
    score_ISR = "log2 CPM vs expression-matched background, study median subtracted",
    cds_reads = "P-sites", motif_depth = "P-sites", pause_PP = "log2 ratio", pause_TTS = "log2 ratio",
    log2_leader_cds = "log2 ratio of P-site densities", log2_trailer_cds = "log2 ratio of P-site densities",
    leader_pct = "% of mRNA P-sites", cds_pct = "% of mRNA P-sites", trailer_pct = "% of mRNA P-sites",
    unique_pct = "% of input reads", rRNA_pct = "% of mapped reads", protein_coding_pct = "% of mapped reads",
    read_length_mode = "nt", active_genes = "genes")
}

#' Library metrics offered as UMAP colourings
#' @param metrics data.table(Run, numeric columns) or NULL (the library_metrics product)
#' @return data.frame(id, name, label, unit, scale); zero rows without a product
#' @keywords internal
rc_umap_metric_specs <- function(metrics) {
  empty <- data.frame(id = character(), name = character(), label = character(), unit = character(), scale = character(),
                      stringsAsFactors = FALSE)
  if (is.null(metrics) || !"Run" %in% names(metrics)) return(empty)
  names_all <- global_metric_names(metrics)
  first <- c("frame0", "score_TOP", "score_ISR", "cds_reads", "pause_PP", "pause_TTS", "log2_leader_cds", "log2_trailer_cds")
  names_all <- c(intersect(first, names_all), setdiff(names_all, first))
  if (!length(names_all)) return(empty)
  labels <- global_metric_labels(names_all)
  units <- rc_umap_metric_units()[names_all]; units[is.na(units)] <- ""
  data.frame(id = rc_umap_extra_id("metric", names_all), name = names_all,
             label = names(labels)[match(names_all, unname(labels))], unit = unname(units),
             scale = ifelse(names_all %in% c("cds_reads", "motif_depth"), "log", "linear"), stringsAsFactors = FALSE)
}

#' Metric colouring in payload order (colour limits = 1st to 99th percentile, as the payload's numeric columns)
#' @param metrics data.table(Run, ...); `name` one of its numeric columns
#' @return list (column message) or NULL when fewer than two libraries have a value
#' @keywords internal
rc_umap_metric_column <- function(metrics, name, runs) {
  spec <- rc_umap_metric_specs(metrics)
  spec <- spec[spec$name == name, , drop = FALSE]
  if (nrow(spec) != 1L) return(NULL)
  v <- as.numeric(metrics[[name]])[match(as.character(runs), as.character(metrics$Run))]
  col <- rc_umap_payload_num(v, spec$scale)
  if (is.null(col)) return(NULL)
  c(list(id = spec$id, label = spec$label, type = "num", unit = spec$unit, n = length(runs), n_missing = col$n_missing,
         b64 = rc_umap_extra_bytes(col$q)), col[c("scale", "lo", "hi", "min", "max")])
}

#' Colours of the QC grades on the UMAP
#'
#' Not qc_grade_colours(): its green / orange pair is 3.4 dE apart for deuteranopes (dataviz validator). These four
#' pass the all-pairs check (worst pair 18.6 dE under colour-vision deficiency); the legend carries the letters.
#' @keywords internal
rc_umap_grade_colours <- function() c(A = "#184f95", B = "#6da7ec", C = "#eda100", D = "#c8502c")

#' QC grade colouring (categorical, levels A to D in that order; "not graded" = grey)
#' @param grades data.frame(Run, grade)
#' @return list (column message) or NULL when no library of the UMAP is graded
#' @keywords internal
rc_umap_grade_column <- function(grades, runs) {
  if (is.null(grades) || !all(c("Run", "grade") %in% names(grades))) return(NULL)
  g <- as.character(grades$grade)[match(as.character(runs), as.character(grades$Run))]
  pal <- rc_umap_grade_colours()
  levels <- names(pal)[names(pal) %in% g]
  if (!length(levels)) return(NULL)
  codes <- match(g, levels) - 1L
  missing <- -1L
  if (anyNA(codes)) { missing <- length(levels); codes[is.na(codes)] <- missing; levels <- c(levels, "not graded") }
  list(id = rc_umap_extra_id("grade"), label = "QC grade", type = "cat", levels = levels, missing = missing,
       colors = unname(pal[levels[levels %in% names(pal)]]), n = length(runs), n_missing = sum(g %in% c(NA, "not graded")),
       note = "A to D from frame-0 share, start-codon peak, depth and codon register (rules: QC page).",
       b64 = rc_umap_extra_bytes(codes))
}

#' Meaning of the UMAP axes: stored label and within-study correlations
#'
#' Reads `UMAP/UMAP_<k>d_axis_annotations.csv` (label per axis; weak associations are marked "weak" there and the
#' word is kept) and `UMAP_<k>d_axis_associations.csv` (Pearson correlation of each axis with gene-set scores, over
#' all libraries and within studies). Used only when both files belong to the current coordinate table
#' (`source_md5`), so a re-fitted UMAP never shows old labels.
#' @param umap_dir directory `<reference>/UMAP`
#' @param embedding "2d" .. "6d"
#' @param source_md5 md5 of the coordinate table, NULL = computed from the file
#' @param annotation_dirs directories searched for the two csv files, in order (first valid one wins)
#' @return list of list(axis, label, tip, n_within, rows = data.frame(module, within_study, pearson)) or NULL
#' @keywords internal
rc_umap_axis_meaning <- function(umap_dir, embedding = "2d", source_md5 = NULL, annotation_dirs = umap_dir) {
  dims <- suppressWarnings(as.integer(sub("d$", "", embedding)))
  if (length(dims) != 1L || is.na(dims)) return(NULL)
  source <- file.path(umap_dir, paste0("UMAP_by_gene_counts", if (dims == 2L) "" else paste0("_", embedding), ".fst"))
  if (is.null(source_md5) && !file.exists(source)) return(NULL)
  if (is.null(source_md5)) source_md5 <- tryCatch(rc_umap_source_md5(source), error = function(e) NULL)
  if (is.null(source_md5)) return(NULL)
  for (dir in annotation_dirs) {
    out <- rc_umap_axis_meaning_dir(dir, embedding, dims, source_md5)
    if (!is.null(out)) return(out)
  }
  NULL
}

#' Directories searched for the axis annotation of a collection: staged (`options(RiboCrypt.umap_axis_dir =)`,
#' one sub-directory per collection), then `<reference>/UMAP`
#' @keywords internal
rc_umap_axis_dirs <- function(experiment, option = getOption("RiboCrypt.umap_axis_dir")) {
  c(if (is.character(option) && length(option) == 1L && !is.na(option)) file.path(path.expand(option), ORFik::name(experiment)),
    file.path(ORFik::refFolder(experiment), "UMAP"))
}

#' @keywords internal
rc_umap_axis_meaning_dir <- function(dir, embedding, dims, source_md5) {
  f_lab <- file.path(dir, paste0("UMAP_", embedding, "_axis_annotations.csv"))
  f_ass <- file.path(dir, paste0("UMAP_", embedding, "_axis_associations.csv"))
  if (!file.exists(f_lab)) return(NULL)
  tryCatch({
    lab <- utils::read.csv(f_lab, stringsAsFactors = FALSE, check.names = FALSE)
    if (!all(c("axis", "label", "source_md5") %in% names(lab)) || nrow(lab) != dims || !setequal(lab$axis, seq_len(dims)) ||
        anyNA(lab$label) || !all(lab$source_md5 == source_md5)) return(NULL)
    ass <- if (file.exists(f_ass)) utils::read.csv(f_ass, stringsAsFactors = FALSE, check.names = FALSE)
    if (!is.null(ass) && (!all(c("axis", "module", "pearson", "within_study", "source_md5") %in% names(ass)) ||
                          !all(ass$source_md5 == source_md5))) ass <- NULL
    lapply(seq_len(dims), function(a) {
      rows <- if (!is.null(ass)) ass[ass$axis == a & is.finite(ass$within_study), c("module", "within_study", "pearson", intersect("n_within", names(ass))), drop = FALSE]
      if (!is.null(rows) && nrow(rows)) rows <- rows[order(-abs(rows$within_study)), , drop = FALSE] else rows <- NULL
      label <- as.character(lab$label[lab$axis == a])
      list(axis = a, label = label, tip = rc_umap_axis_tip(a, label, rows),
           rows = if (!is.null(rows)) lapply(seq_len(nrow(rows)), function(i) list(module = rows$module[i],
             within_study = round(rows$within_study[i], 2), pearson = round(rows$pearson[i], 2))))
    })
  }, error = function(e) NULL)
}

#' md5 of a UMAP coordinate table, memoised per file and modification time
#' @keywords internal
rc_umap_source_md5 <- function(source) {
  key <- paste("md5", source, as.numeric(file.mtime(source)))
  hit <- .rc_umap_payload_env[[key]]
  if (is.null(hit)) { hit <- unname(tools::md5sum(source)); .rc_umap_payload_env[[key]] <- hit }
  hit
}

#' Tooltip of an axis title
#' @keywords internal
rc_umap_axis_tip <- function(axis, label, rows = NULL) {
  head <- sprintf("UMAP %d: %s.", axis, label)
  if (is.null(rows) || !nrow(rows)) return(paste(head, "Exploratory association with gene-set scores; (+) / (-) = direction."))
  n <- if ("n_within" %in% names(rows)) rows$n_within[1] else NA
  paste0(head, " Within-study Pearson correlation of this axis with gene-set scores",
         if (is.finite(n)) sprintf(" (%s libraries of studies with >= 3 libraries, study means removed)", format(n, big.mark = ",")) else " (study means removed)", ": ",
         paste(sprintf("%s %+.2f", rows$module, rows$within_study), collapse = ", "),
         ". Exploratory, no test; the label names the two strongest, \"weak\" = |r| < 0.2. UMAP axes have no intrinsic meaning: the fit is not ordered like principal components.")
}
