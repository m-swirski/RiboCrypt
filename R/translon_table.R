# Translon table (app v2, Translons -> Table): translon classes, the derived columns every table
# gets (start codon class, P-sites, in-frame share, CDS-relative position), filters built from the
# columns a table actually has (the 112 public tables differ: 12 columns are shared by all, others
# exist in some species only) and the plots that follow the filter.

#' Translon classes in display order (table `type` value -> label)
#' @keywords internal
translon_class_labels <- function() {
  c(uORF = "uORF", uoORF = "uoORF", NTE = "NTE", CTE = "CTE", doORF = "doORF", dORF = "dORF",
    INTRONS = "intron ORF", ncORF = "ncRNA ORF")
}

#' One-line definition of each translon class (help text)
#' @keywords internal
translon_class_help <- function() {
  c(uORF = "upstream ORF, inside the 5' leader", uoORF = "upstream ORF overlapping the CDS start",
    NTE = "N-terminal extension of the CDS (upstream in-frame start)",
    CTE = "C-terminal extension of the CDS (stop-codon readthrough)",
    doORF = "downstream ORF overlapping the CDS stop", dORF = "downstream ORF, inside the 3' trailer",
    INTRONS = "ORF in a retained intron", ncORF = "ORF on a non-coding RNA")
}

#' Colours of the translon classes (Okabe-Ito based, as the paper figures)
#' @param types character, class values present (unknown classes get grey shades)
#' @keywords internal
translon_class_colors <- function(types = names(translon_class_labels())) {
  base <- c(uORF = "#D55E00", uoORF = "#E69F00", NTE = "#CC79A7", CTE = "#882255",
            doORF = "#56B4E9", dORF = "#0072B2", INTRONS = "#009E73", ncORF = "#8C8C8C")
  types <- unique(as.character(types))
  extra <- setdiff(types, names(base))
  out <- c(base, stats::setNames(grDevices::gray.colors(max(1L, length(extra)), 0.35, 0.75)[seq_along(extra)], extra))
  out[types]
}

#' Order class values: known classes first (display order), then the rest alphabetically
#' @keywords internal
translon_class_order <- function(types) {
  types <- unique(as.character(types[!is.na(types)]))
  known <- names(translon_class_labels())
  c(intersect(known, types), sort(setdiff(types, known)))
}

#' Display label of class values
#' @keywords internal
translon_class_label <- function(types) {
  lab <- unname(translon_class_labels()[as.character(types)])
  ifelse(is.na(lab), as.character(types), lab)
}

#' Near-cognate start codons (one substitution from ATG)
#' @keywords internal
translon_near_cognate_codons <- function() {
  c("CTG", "GTG", "TTG", "ACG", "AGG", "AAG", "ATA", "ATC", "ATT")
}

#' Start codon class: "ATG", "near-cognate", "other" or "unknown"
#' @param codons character (NA = unknown)
#' @keywords internal
translon_start_class <- function(codons) {
  codons <- toupper(as.character(codons))
  out <- rep("other", length(codons))
  out[codons %in% translon_near_cognate_codons()] <- "near-cognate"
  out[codons %in% "ATG"] <- "ATG"
  out[is.na(codons) | !nzchar(codons)] <- "unknown"
  out
}

#' Start codon of every translon from the columns of the table
#'
#' `start_codons` when present (87 of 112 tables), else the first codon of `sequence_DNA`. The
#' protein sequence cannot be used: the tables translate near-cognate starts as M.
#' @param dt translon table
#' @return character (NA when the table carries no start codon)
#' @keywords internal
translon_table_start_codons <- function(dt) {
  if ("start_codons" %in% names(dt)) return(toupper(as.character(dt$start_codons)))
  if ("sequence_DNA" %in% names(dt)) return(toupper(substr(dt$sequence_DNA, 1L, 3L)))
  rep(NA_character_, nrow(dt))
}

#' Parse "chr:start-end:strand" coordinates
#' @return data.table(seqnames, start, end, strand)
#' @keywords internal
translon_parse_coordinates <- function(x) {
  m <- regmatches(x, regexec("^(.+):([0-9]+)-([0-9]+):([-+*])$", x))
  ok <- lengths(m) == 5L
  get <- function(i) vapply(m, function(v) if (length(v) == 5L) v[i] else NA_character_, character(1))
  data.table::data.table(seqnames = get(2L), start = as.integer(get(3L)), end = as.integer(get(4L)),
                         strand = get(5L))
}

#' Translon table with the derived columns used by filters, plots and the card
#'
#' Adds (prefix `rc_`, so the original columns are kept as they are): `rc_row` (row of the stored
#' table), `rc_class`, `rc_start_codon`, `rc_start_class`, `rc_psites` (F1 + F2 + F3),
#' `rc_frame_share` (F1 / P-sites: share of P-sites in the translon's own frame), `rc_length` (nt
#' incl. stop, from the protein sequence: the `length` column of some tables counts only the
#' extension of NTEs).
#' @param dt translon table (data.table, not modified)
#' @param start_codons optional character, start codons derived elsewhere (genome)
#' @return data.table
#' @keywords internal
translon_prepare_table <- function(dt, start_codons = NULL) {
  stopifnot(is.data.frame(dt))
  x <- data.table::copy(data.table::as.data.table(dt))
  x[, rc_row := seq_len(.N)]
  x[, rc_class := if ("type" %in% names(x)) as.character(type) else NA_character_]
  codons <- translon_table_start_codons(x)
  if (!is.null(start_codons) && length(start_codons) == nrow(x)) codons[is.na(codons)] <- start_codons[is.na(codons)]
  x[, rc_start_codon := codons]
  x[, rc_start_class := translon_start_class(codons)]
  frames <- intersect(c("F1", "F2", "F3"), names(x))
  psites <- if (length(frames)) rowSums(as.matrix(x[, frames, with = FALSE]), na.rm = TRUE) else NA_real_
  x[, rc_psites := psites]
  x[, rc_frame_share := if ("F1" %in% names(x)) ifelse(psites > 0, F1 / psites, NA_real_) else NA_real_]
  len <- if ("sequence_AA" %in% names(x)) 3L * nchar(x$sequence_AA) else NA_integer_
  if ("length" %in% names(x)) len <- ifelse(is.na(len) | len == 0L, as.integer(x$length), len)
  x[, rc_length := as.integer(len)]
  data.table::setattr(x, "exp", attr(dt, "exp"))
  x[]
}

#' Numeric score columns offered as minimum filters (only those present in the table)
#' @keywords internal
translon_score_columns <- function() {
  c(ORFScores = "ORF score", rc_psites = "P-sites", rc_frame_share = "In-frame share",
    frame_bias = "Frame bias", mapability_score = "Mappability", phyloCSF_score = "PhyloCSF",
    loc_prediction_score = "Localisation score")
}

#' Filters a table supports, from the columns it has
#' @param x output of translon_prepare_table
#' @return list(classes, class_counts, start_classes, length, scores (named label vector),
#' biotypes, methods, localisations, ti, has_ids)
#' @keywords internal
translon_filter_spec <- function(x) {
  choices <- function(col) if (col %in% names(x)) {
    v <- sort(unique(as.character(x[[col]])))
    v[!is.na(v) & nzchar(v)]
  } else character()
  classes <- translon_class_order(x$rc_class)
  scores <- translon_score_columns()
  scores <- scores[names(scores) %in% names(x)]
  scores <- scores[vapply(names(scores), function(s) any(is.finite(x[[s]])), logical(1))]
  list(classes = classes, class_counts = table(factor(x$rc_class, classes)),
       start_classes = intersect(c("ATG", "near-cognate", "other", "unknown"), unique(x$rc_start_class)),
       length = if (any(!is.na(x$rc_length))) range(x$rc_length, na.rm = TRUE) else NULL,
       scores = scores, biotypes = choices("biotype"), methods = choices("primary_isoform_method"),
       localisations = choices("loc_prediction"), ti = choices("ti_support"), has_ids = "ID" %in% names(x))
}

#' Default (no-op) filter values for a table
#' @keywords internal
translon_default_filters <- function(spec) {
  list(class = spec$classes, start_class = spec$start_classes, length = spec$length,
       score_column = NULL, score_min = NULL, biotype = NULL, method = NULL, localisation = NULL,
       structures = NULL, search = "")
}

#' Apply the Table filters
#' @param x output of translon_prepare_table
#' @param f list: class, start_class (character), length (min, max), score_column + score_min,
#' biotype, method, localisation, ti (TI support classes) (character or NULL = all), structures (character IDs with a
#' structure prediction, or NULL = no filter), search (text: gene, transcript, ID or coordinates)
#' @return filtered data.table
#' @keywords internal
translon_apply_filters <- function(x, f) {
  keep <- rep(TRUE, nrow(x))
  if (!is.null(f$class)) keep <- keep & x$rc_class %in% f$class
  if (!is.null(f$start_class)) keep <- keep & x$rc_start_class %in% f$start_class
  if (length(f$length) == 2L) {
    keep <- keep & !is.na(x$rc_length) & x$rc_length >= f$length[1] & x$rc_length <= f$length[2]
  }
  if (length(f$score_column) == 1L && f$score_column %in% names(x) && length(f$score_min) == 1L &&
      is.finite(f$score_min)) {
    v <- x[[f$score_column]]
    keep <- keep & !is.na(v) & v >= f$score_min
  }
  in_set <- function(col, values) if (length(values) && col %in% names(x)) x[[col]] %in% values else TRUE
  keep <- keep & in_set("biotype", f$biotype) & in_set("primary_isoform_method", f$method) &
    in_set("loc_prediction", f$localisation) & in_set("ti_support", f$ti)
  if (!is.null(f$structures)) keep <- keep & if ("ID" %in% names(x)) x$ID %in% f$structures else FALSE
  if (length(f$search) == 1L && !is.na(f$search) && nzchar(trimws(f$search))) {
    cols <- intersect(c("external_gene_name", "ensembl_gene_id", "ensembl_tx_name", "ID", "coordinates"), names(x))
    pattern <- toupper(trimws(f$search))
    hit <- Reduce(`|`, lapply(cols, function(col) grepl(pattern, toupper(x[[col]]), fixed = TRUE)), FALSE)
    keep <- keep & hit
  }
  x[which(keep)]
}

#' Start of each translon relative to its transcript's CDS start (nt; 0 = CDS start)
#' @param tx_start integer, translon start in transcript coordinates (1-based)
#' @param tx character, transcript id of each translon
#' @param leader_widths named integer, 5' leader width per transcript (no entry = no CDS)
#' @return integer (NA when unknown)
#' @keywords internal
translon_cds_offset <- function(tx_start, tx, leader_widths) {
  w <- leader_widths[as.character(tx)]
  as.integer(tx_start - unname(w) - 1L)
}

#' Start of each translon in transcript coordinates (1-based), from the translon ranges
#' @param grl GRangesList of the translons (ranges .rds)
#' @param tx_grl GRangesList of transcript exons by transcript id
#' @param tx character, transcript id of each translon
#' @return integer (NA when the transcript is unknown)
#' @keywords internal
translon_tx_starts <- function(grl, tx_grl, tx) {
  out <- rep(NA_integer_, length(grl))
  ok <- !is.na(tx) & tx %in% names(tx_grl)
  if (!any(ok)) return(out)
  starts <- ORFik::startSites(grl[ok], asGR = TRUE, is.sorted = TRUE)
  starts <- GenomicRanges::GRanges(as.character(GenomicRanges::seqnames(starts)), IRanges::ranges(starts),
                                   GenomicRanges::strand(starts))  # drop unused sequence levels
  mapped <- tryCatch(as.integer(GenomicRanges::start(ORFik::pmapToTranscriptF(starts, tx_grl[tx[ok]]))),
                     error = function(e) NA_integer_)
  out[ok] <- mapped
  out[out == 0L] <- NA_integer_
  out
}

#' Plot layout shared by the translon plots
#' @keywords internal
translon_plot_layout <- function(p, ...) {
  plotly::layout(p, font = list(family = "Helvetica, Arial, sans-serif", size = 12),
                 paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
                 margin = list(l = 60, r = 20, t = 30, b = 50), ...) |>
    plotly::config(displaylogo = FALSE, modeBarButtonsToRemove = c("lasso2d", "select2d"))
}

#' Message plot (no data)
#' @keywords internal
translon_empty_plot <- function(text) {
  translon_plot_layout(plotly::plot_ly(type = "scatter", mode = "markers"),
                       xaxis = list(visible = FALSE), yaxis = list(visible = FALSE),
                       annotations = list(list(text = text, showarrow = FALSE, xref = "paper", yref = "paper",
                                               x = 0.5, y = 0.5, font = list(size = 14, color = "#777"))))
}

#' Class composition (bar per class)
#' @keywords internal
translon_plot_classes <- function(x) {
  if (!nrow(x)) return(translon_empty_plot("No translons pass the filters"))
  classes <- translon_class_order(x$rc_class)
  n <- as.integer(table(factor(x$rc_class, classes)))
  translon_plot_layout(plotly::plot_ly(
    x = translon_class_label(classes), y = n, type = "bar", marker = list(color = unname(translon_class_colors(classes))),
    text = format(n, big.mark = ","), textposition = "outside", hoverinfo = "text",
    hovertext = sprintf("%s: %s translons (%.1f%%)<br>%s", translon_class_label(classes), format(n, big.mark = ","),
                        100 * n / sum(n), translon_class_help()[classes] %|NA|% "")),
    xaxis = list(title = "", categoryorder = "array", categoryarray = translon_class_label(classes)),
    yaxis = list(title = "Translons"), showlegend = FALSE)
}

`%|NA|%` <- function(a, b) ifelse(is.na(a), b, a)

#' Length distribution per class (box plots, log axis)
#' @keywords internal
translon_plot_lengths <- function(x) {
  if (!nrow(x) || all(is.na(x$rc_length))) return(translon_empty_plot("No lengths in this table"))
  classes <- translon_class_order(x$rc_class)
  cols <- translon_class_colors(classes)
  p <- plotly::plot_ly()
  for (cl in classes) {
    v <- x$rc_length[x$rc_class == cl] / 3
    p <- plotly::add_trace(p, y = v, type = "box", name = translon_class_label(cl), boxpoints = FALSE,
                           marker = list(color = cols[[cl]]), line = list(color = cols[[cl]]),
                           fillcolor = grDevices::adjustcolor(cols[[cl]], 0.35))
  }
  translon_plot_layout(p, yaxis = list(title = "Length (codons incl. stop)", type = "log"), showlegend = FALSE)
}

#' Start codon usage per class (stacked bars, share of the class)
#' @keywords internal
translon_plot_starts <- function(x) {
  if (!nrow(x)) return(translon_empty_plot("No translons pass the filters"))
  if (all(is.na(x$rc_start_codon))) return(translon_empty_plot("This table has no start codon column"))
  classes <- translon_class_order(x$rc_class)
  codon <- ifelse(is.na(x$rc_start_codon), "unknown", x$rc_start_codon)
  top <- names(sort(table(codon), decreasing = TRUE))
  top <- c(intersect(c("ATG", "CTG", "GTG", "TTG"), top), setdiff(top, c("ATG", "CTG", "GTG", "TTG")))
  if (length(top) > 6L) { codon[!codon %in% top[1:5]] <- "other"; top <- c(top[1:5], "other") }
  tab <- table(factor(x$rc_class, classes), factor(codon, unique(top)))
  share <- sweep(tab, 1, pmax(rowSums(tab), 1), "/")
  pal <- c(ATG = "#0072B2", CTG = "#D55E00", GTG = "#E69F00", TTG = "#CC79A7", unknown = "#BBBBBB", other = "#999999")
  p <- plotly::plot_ly()
  for (cd in colnames(tab)) {
    p <- plotly::add_trace(p, x = translon_class_label(classes), y = 100 * share[, cd], type = "bar", name = cd,
                           marker = list(color = if (cd %in% names(pal)) pal[[cd]] else "#777777"), hoverinfo = "text",
                           hovertext = sprintf("%s, %s: %s (%.1f%%)", translon_class_label(classes), cd,
                                               format(tab[, cd], big.mark = ","), 100 * share[, cd]))
  }
  translon_plot_layout(p, barmode = "stack", yaxis = list(title = "Share of class (%)"),
                       xaxis = list(title = "", categoryorder = "array", categoryarray = translon_class_label(classes)),
                       legend = list(orientation = "h", y = 1.12))
}

#' Translon start relative to the CDS start (histogram per class)
#' @param offset integer, output of translon_cds_offset per row of x
#' @param window integer, plotted range (+- nt)
#' @keywords internal
translon_plot_position <- function(x, offset, window = 600L) {
  ok <- !is.na(offset)
  if (!any(ok)) return(translon_empty_plot("No transcript positions (no translon ranges file, or no translon on a coding transcript)"))
  classes <- translon_class_order(x$rc_class[ok])
  cols <- translon_class_colors(classes)
  p <- plotly::plot_ly()
  for (cl in classes) {
    v <- pmin(pmax(offset[ok][x$rc_class[ok] == cl], -window), window)
    p <- plotly::add_trace(p, x = v, type = "histogram", name = translon_class_label(cl),
                           xbins = list(start = -window, end = window, size = 15), marker = list(color = cols[[cl]]))
  }
  translon_plot_layout(p, barmode = "stack", xaxis = list(title = sprintf("Start relative to CDS start (nt; clipped at +-%d)", window),
                                                          zeroline = TRUE), yaxis = list(title = "Translons"),
                       legend = list(orientation = "h", y = 1.12),
                       shapes = list(list(type = "line", x0 = 0, x1 = 0, yref = "paper", y0 = 0, y1 = 1,
                                          line = list(color = "#333", dash = "dot", width = 1))))
}

#' Score vs length scatter, coloured by class
#'
#' WebGL (`scattergl`) on desktop when there are many points, SVG on phones (Android WebGL bug)
#' with at most `phone_max` points (evenly spaced rows).
#' @param score character, score column (default ORFScores)
#' @keywords internal
translon_plot_score_length <- function(x, score = "ORFScores", is_cellphone = FALSE, phone_max = 3000L,
                                       webgl_min = 2000L, source = "translon_score") {
  if (!nrow(x) || !score %in% names(x)) return(translon_empty_plot("No score column"))
  idx <- which(is.finite(x[[score]]) & !is.na(x$rc_length))
  if (is_cellphone && length(idx) > phone_max) idx <- idx[unique(round(seq(1, length(idx), length.out = phone_max)))]
  type <- if (!is_cellphone && length(idx) >= webgl_min) "scattergl" else "scatter"
  d <- x[idx]
  classes <- translon_class_order(d$rc_class)
  cols <- translon_class_colors(classes)
  gene <- if ("external_gene_name" %in% names(d)) d$external_gene_name else rep("", nrow(d))
  gene[is.na(gene) | !nzchar(gene)] <- if ("ensembl_gene_id" %in% names(d)) d$ensembl_gene_id[is.na(gene) | !nzchar(gene)] else ""
  p <- plotly::plot_ly(source = source)
  for (cl in classes) {
    s <- d$rc_class == cl
    p <- plotly::add_trace(p, x = d$rc_length[s] / 3, y = d[[score]][s], type = type, mode = "markers",
                           name = translon_class_label(cl), customdata = d$rc_row[s],
                           marker = list(color = cols[[cl]], size = 5, opacity = 0.6), hoverinfo = "text",
                           hovertext = sprintf("%s %s<br>%s<br>%d codons, %s %.2f", translon_class_label(cl), gene[s],
                                               d$coordinates[s], d$rc_length[s] %/% 3L, translon_score_columns()[score] %|NA|% score,
                                               d[[score]][s]))
  }
  translon_plot_layout(p, xaxis = list(title = "Length (codons)", type = "log"),
                       yaxis = list(title = translon_score_columns()[score] %|NA|% score),
                       legend = list(orientation = "h", y = 1.12)) |>
    plotly::event_register("plotly_click")
}
